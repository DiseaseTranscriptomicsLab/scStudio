# Download an scStudio session from the public server as <token>.zip, through the Save Session button.
#   Rscript download_session.R <token> <out_dir>

suppressMessages({library(chromote); library(jsonlite)})
args <- commandArgs(TRUE); token <- args[1]; out_dir <- args[2]
server <- "https://compbio.imm.medicina.ulisboa.pt/app_direct_i"
module_url <- function(id) sprintf("%s/scStudio_%s/_/", server, id)
step_timeout <- 1800
now <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC")

# ---- browser helpers ---------------------------------------------------------------------------
js <- function(b, code, await = FALSE)
  b$Runtime$evaluate(code, awaitPromise = await, returnByValue = TRUE, timeout_ = 600)$result$value
wait_for <- function(b, code, timeout = 300, every = 1) {
  t0 <- Sys.time()
  repeat {
    if (isTRUE(tryCatch(js(b, code), error = function(e) NULL))) return(TRUE)
    if (difftime(Sys.time(), t0, units = "secs") > timeout) return(FALSE)
    Sys.sleep(every)
  }
}
notes <- function(b) tryCatch(js(b, "Array.from(document.querySelectorAll('.shiny-notification-content-text, .shiny-notification-content')).map(e => e.innerText.trim()).filter((v,i,a) => v && a.indexOf(v) === i).join(' | ')"), error = function(e) "")
click <- function(b, id) js(b, sprintf("document.getElementById('%s').click(); true", id))
has_option <- function(id, value)
  sprintf("Array.from(document.querySelectorAll('#%s option')).some(o => o.value === '%s') || (function(){ var s = $('#%s')[0]; return !!(s && s.selectize && s.selectize.options['%s']); })()", id, value, id, value)
# idle = no progress bar shown and Shiny not busy, for 3 checks in a row
idle_js <- "document.querySelectorAll('.shiny-progress-notification, .shiny-progress').length === 0 && !document.documentElement.classList.contains('shiny-busy')"
wait_idle <- function(b, timeout) {
  t0 <- Sys.time(); ok <- 0
  repeat {
    ok <- if (isTRUE(tryCatch(js(b, idle_js), error = function(e) FALSE))) ok + 1 else 0
    if (ok >= 3) return(TRUE)
    if (difftime(Sys.time(), t0, units = "secs") > timeout) return(FALSE)
    Sys.sleep(1)
  }
}
set_text <- function(b, id, value)
  js(b, sprintf("var e = document.getElementById('%s'); e.value = '%s'; $(e).trigger('change'); true", id, value))
set_select <- function(b, id, values) {
  v <- toJSON(as.character(values))
  js(b, sprintf("var e = $('#%s')[0]; if (e.selectize) { e.selectize.setValue(%s); } else { $(e).val(%s.length === 1 && !e.multiple ? %s[0] : %s).trigger('change'); } true", id, v, v, v, v))
}
set_radio <- function(b, id, value)
  js(b, sprintf("var r = document.querySelector('input[name=\"%s\"][value=\"%s\"]'); r.click(); $(r).trigger('change'); true", id, value))

# open a navbar tab: Shiny only renders the controls of the visible tab
show_tab <- function(b, name) {
  js(b, sprintf("var a = Array.from(document.querySelectorAll('.navbar a, .nav a')).find(x => x.innerText.trim() === '%s'); if (a) a.click(); !!a", name))
  Sys.sleep(3)
}
disconnected_js <- "!!document.getElementById('shiny-disconnected-overlay')"

open_module <- function(id) {
  b <- ChromoteSession$new(width = 1500, height = 1100)
  # ShinyProxy may first start the module's container: do not block on the page load event
  b$Page$navigate(module_url(id), wait_ = FALSE)
  if (!wait_for(b, "!!window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && (!!document.getElementById('upload_session') || !!document.getElementById('upload_token'))", 300))
    stop("module ", id, " did not load")
  Sys.sleep(3)
  b
}
load_token <- function(b, token) {
  # analysis modules open with a welcome dialog that already asks for the token
  if (!isTRUE(js(b, "!!document.getElementById('upload_token')"))) click(b, "upload_session")
  if (!wait_for(b, "!!document.getElementById('upload_token')", 60)) stop("upload dialog did not open")
  Sys.sleep(1); set_text(b, "upload_token", token); Sys.sleep(1)
  click(b, "ok_upload_session")
  wait_for(b, sprintf("(document.getElementById('session_id')||{}).innerText.includes('%s')", token), 600)
  if (!wait_idle(b, step_timeout)) stop("session ", token, " did not finish loading")
  if (grepl("Session is not valid|Invalid token", paste(notes(b), js(b, "document.body.innerText"))))
    stop("session ", token, " not valid")
  Sys.sleep(2)
}

# ---- logging -------------------------------------------------------------------------------------
b <- open_module("DATA"); load_token(b, token)
click(b, "save_session")
wait_for(b, "!!document.querySelector('#ok_download') && document.querySelector('#ok_download').getAttribute('href') !== ''", 60)
Sys.sleep(1)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
b$Browser$setDownloadBehavior(behavior = "allow", downloadPath = normalizePath(out_dir))
click(b, "ok_download")
zf <- file.path(out_dir, paste0(token, ".zip"))
t0 <- Sys.time(); last <- -1
repeat {
  Sys.sleep(5)
  partial <- list.files(out_dir, pattern = "crdownload$")
  done <- list.files(out_dir, pattern = "\\.zip$", full.names = TRUE)
  if (length(done) && !length(partial)) break
  if (difftime(Sys.time(), t0, units = "secs") > 1800) stop("download did not finish")
}
if (!file.exists(zf)) file.rename(done[1], zf)
message("saved ", zf, " (", round(file.size(zf)/1e6, 1), " MB)")
b$close()
