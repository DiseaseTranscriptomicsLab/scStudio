# Upload the Seurat test objects to an scStudio deployment through a real (headless) Chrome,
# download the resulting session and delete it from the server afterwards.
#
# Usage (from this folder):
#   Rscript run_browser_upload.R [base_url] [case ...]
#   base_url defaults to the public deployment; give e.g. http://localhost:3838 for local Docker.
#   Add --delete to remove each test session from the server afterwards. By default sessions are
#   KEPT, and their tokens are appended to session_tokens.csv so they can be retrieved later
#   (check with retrieve_sessions.R).
# Output: results/browser/<case>.zip (session export), <case>_*.png (screenshots),
#         results/browser_log.csv (outcome, message shown to the user, timings).
# Then check each zip with:  Rscript verify_import.R zip <case> results/browser/<case>.zip

library(chromote)
library(jsonlite)
isTRUE_vec <- function(x) !is.na(x) & as.logical(x)

args <- commandArgs(trailingOnly = TRUE)
base_url <- if (length(args) && grepl("^http", args[1])) args[1] else
  "https://compbio.imm.medicina.ulisboa.pt/app_direct_i/scStudio_DATA/_/"
delete_sessions <- "--delete" %in% args
cases <- args[!grepl("^http|^--", args)]
if (!length(cases)) cases <- sub("\\.rds$", "", list.files("inputs", "\\.rds$"))
out_dir <- file.path("results", "browser")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

js <- function(b, code, await = FALSE)
  b$Runtime$evaluate(code, awaitPromise = await, returnByValue = TRUE, timeout_ = 600)$result$value

wait_for <- function(b, code, timeout = 300, every = 1) {
  t0 <- Sys.time()
  repeat {
    v <- tryCatch(js(b, code), error = function(e) NULL)
    if (isTRUE(v)) return(as.numeric(difftime(Sys.time(), t0, units = "secs")))
    if (difftime(Sys.time(), t0, units = "secs") > timeout) return(NA_real_)
    Sys.sleep(every)
  }
}
notifications <- function(b)
  js(b, "Array.from(document.querySelectorAll('.shiny-notification-content-text')).map(e => e.innerText).join(' | ')")
click <- function(b, id) js(b, sprintf("document.getElementById('%s').click(); true", id))

run_case <- function(case) {
  rds <- normalizePath(file.path("inputs", paste0(case, ".rds")))
  log <- list(case = case, server = base_url, started = format(Sys.time()), upload_s = NA,
              load_s = NA, add_samples_s = NA, download_s = NA, outcome = "", user_message = "",
              token = "", saved = FALSE, deleted = FALSE)
  b <- ChromoteSession$new(width = 1500, height = 1100)
  on.exit(try(b$close(), silent = TRUE))
  shot <- function(step) b$screenshot(file.path(out_dir, paste0(case, "_", step, ".png")))

  b$Page$navigate(base_url)
  if (is.na(wait_for(b, "!!document.querySelector('input#seurat_upload') && !!window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected()", 180))) {
    log$outcome <- "app did not load"; shot("load_error"); return(log)
  }
  Sys.sleep(2)
  log$token <- sub("Session token: ", "", js(b, "(document.getElementById('session_id')||{}).innerText || ''"))
  js(b, sprintf("Shiny.setInputValue('upload_id', '%s'); document.getElementById('upload_id').value = '%s'; true", case, case))

  # 1. upload the file through the file input
  doc <- b$DOM$getDocument()
  node <- b$DOM$querySelector(doc$root$nodeId, "input#seurat_upload")$nodeId
  b$DOM$setFileInputFiles(files = list(rds), nodeId = node)
  log$upload_s <- wait_for(b, "(document.querySelector('#seurat_upload_progress .progress-bar')||{}).innerText === 'Upload complete'", 600)
  if (is.na(log$upload_s)) { log$outcome <- "upload did not complete"; shot("upload"); return(log) }

  # 2. Load (load_srt runs on the server)
  t0 <- Sys.time(); click(b, "view_upload")
  wait_for(b, "document.querySelectorAll('.shiny-notification-content-text').length > 0 || document.querySelector('html').classList.contains('shiny-busy') === false && Array.from(document.querySelectorAll('#selectCountMatrices option')).length > 0", 600)
  Sys.sleep(3)
  log$load_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  log$user_message <- notifications(b)
  shot("after_load")
  loaded <- isTRUE(js(b, sprintf("Array.from(document.querySelectorAll('#selectCountMatrices option')).some(o => o.value === '%s')", case)))
  if (!loaded) { log$outcome <- "not loaded"; return(if (delete_sessions) cleanup(b, log) else log) }

  # 3. Add samples: merge into the session's raw count matrix and save it on the server
  t0 <- Sys.time(); click(b, "kickoff")
  done <- wait_for(b, "Array.from(document.querySelectorAll('.shiny-notification-content-text')).some(e => e.innerText.includes('Dataset ready for analysis'))", 900)
  log$add_samples_s <- if (is.na(done)) NA else as.numeric(difftime(Sys.time(), t0, units = "secs"))
  log$user_message <- notifications(b)
  shot("after_add_samples")
  if (is.na(done)) { log$outcome <- "add samples did not finish"; return(if (delete_sessions) cleanup(b, log) else log) }

  # 4. Save the session on the server (Save Session > Save current session), then download
  #    the zip (same request the Download button makes)
  click(b, "save_session")
  wait_for(b, "!!document.querySelector('#ok_current_session')", 60)
  Sys.sleep(1); click(b, "ok_current_session")
  wait_for(b, "!document.querySelector('.modal.in') && document.querySelector('html').classList.contains('shiny-busy') === false", 120)
  Sys.sleep(2)
  log$saved <- TRUE
  click(b, "save_session")
  wait_for(b, "!!document.querySelector('#ok_download') && document.querySelector('#ok_download').getAttribute('href') !== ''", 60)
  Sys.sleep(1)
  t0 <- Sys.time()
  b64 <- js(b, "fetch(document.getElementById('ok_download').href).then(r => r.arrayBuffer()).then(buf => {
      let s = ''; const bytes = new Uint8Array(buf);
      for (let i = 0; i < bytes.length; i += 32768) s += String.fromCharCode.apply(null, bytes.subarray(i, i + 32768));
      return btoa(s); })", await = TRUE)
  log$download_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  writeBin(base64_dec(b64), file.path(out_dir, paste0(case, ".zip")))
  js(b, "Array.from(document.querySelectorAll('.modal button')).filter(x => x.innerText.trim() === 'Cancel').forEach(x => x.click()); true")
  Sys.sleep(1)
  log$outcome <- "session saved and exported"
  if (delete_sessions) cleanup(b, log) else log
}

cleanup <- function(b, log) {
  # 5. delete the test session from the server
  try({
    click(b, "delete_session")
    if (!is.na(wait_for(b, "!!document.getElementById('ok_delete_session')", 30))) {
      Sys.sleep(1); click(b, "ok_delete_session"); Sys.sleep(3); log$deleted <- TRUE
    }
  }, silent = TRUE)
  log
}

fields <- c("case", "outcome", "user_message", "upload_s", "load_s", "add_samples_s",
            "download_s", "token", "saved", "deleted")
logs <- list()
for (case in cases) {
  message("== ", case)
  logs[[case]] <- tryCatch(run_case(case), error = function(e)
    list(case = case, outcome = paste("script error:", conditionMessage(e))))
  message("   ", logs[[case]]$outcome, " | ", logs[[case]]$user_message)
  Sys.sleep(5)   # one case at a time, gently
}
log_df <- do.call(rbind, lapply(logs, function(x) {
  x <- x[fields]; names(x) <- fields
  as.data.frame(lapply(x, function(v) if (is.null(v) || !length(v)) NA else v))
}))
log_file <- file.path("results", "browser_log.csv")
if (file.exists(log_file)) {
  old <- read.csv(log_file)
  for (f in setdiff(fields, names(old))) old[[f]] <- NA
  log_df <- rbind(old[!old$case %in% log_df$case, fields], log_df)
}
write.csv(log_df, log_file, row.names = FALSE)
print(log_df[, c("case", "outcome", "token", "saved", "deleted")])

# Keep a permanent record of every session kept on the server
kept <- log_df[log_df$case %in% names(logs) & isTRUE_vec(log_df$saved) & !isTRUE_vec(log_df$deleted), ]
if (nrow(kept)) {
  commit <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) NA)
  manifest <- read.csv("manifest.csv")
  rec <- data.frame(case = kept$case, token = kept$token, server = base_url,
                    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                    input_md5 = manifest$md5[match(kept$case, manifest$case)],
                    tests_commit = commit, retrieved_ok = NA, last_checked = NA)
  tok_file <- "session_tokens.csv"
  if (file.exists(tok_file)) rec <- rbind(read.csv(tok_file), rec)
  write.csv(rec, tok_file, row.names = FALSE)
  message("Tokens recorded in ", tok_file)
}
