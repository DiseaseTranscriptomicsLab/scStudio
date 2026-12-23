# Check that the kept test sessions can be retrieved from scStudio by token, as a user would:
# a fresh Chrome (no cookies, so a new ShinyProxy session) > Upload Session > Insert token.
# The retrieved session is downloaded and checked against the truth again (verify_import.R).
#
# Usage (from this folder):  Rscript retrieve_sessions.R [token ...]
#   With no tokens, checks every token in session_tokens.csv.
# Updates retrieved_ok / last_checked in session_tokens.csv; zips go to results/retrieved/.

library(chromote)
library(jsonlite)

tok_file <- "session_tokens.csv"
tokens <- read.csv(tok_file)
args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args)) which(tokens$token %in% args) else seq_len(nrow(tokens))
out_dir <- file.path("results", "retrieved")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

js <- function(b, code, await = FALSE)
  b$Runtime$evaluate(code, awaitPromise = await, returnByValue = TRUE, timeout_ = 600)$result$value
wait_for <- function(b, code, timeout = 300) {
  t0 <- Sys.time()
  repeat {
    if (isTRUE(tryCatch(js(b, code), error = function(e) NULL))) return(TRUE)
    if (difftime(Sys.time(), t0, units = "secs") > timeout) return(FALSE)
    Sys.sleep(1)
  }
}

retrieve <- function(token, case, server) {
  cm <- Chromote$new(browser = Chrome$new())          # separate Chrome process: no shared cookies
  on.exit(try(cm$close(), silent = TRUE))
  b <- ChromoteSession$new(parent = cm, width = 1500, height = 1100)
  b$Page$navigate(server)
  if (!wait_for(b, "!!window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && !!document.getElementById('upload_session')", 180))
    return("app did not load")
  Sys.sleep(2)
  js(b, "document.getElementById('upload_session').click(); true")
  if (!wait_for(b, "!!document.getElementById('upload_token')", 30)) return("upload dialog did not open")
  Sys.sleep(1)
  js(b, sprintf("var e = document.getElementById('upload_token'); e.value = '%s'; $(e).trigger('change'); Shiny.setInputValue('upload_token', '%s'); true", token, token))
  Sys.sleep(1)
  js(b, "document.getElementById('ok_upload_session').click(); true")
  ok <- wait_for(b, "Array.from(document.querySelectorAll('#availableCountMatrices option')).some(o => o.value === 'rawCountMatrix') || document.body.innerText.includes('Invalid token')", 300)
  b$screenshot(file.path(out_dir, paste0(case, "_", token, ".png")))
  if (isTRUE(js(b, "document.body.innerText.includes('Invalid token')"))) return("invalid token (session not found on server)")
  if (!ok) return("session did not load")
  shown <- js(b, "(document.getElementById('session_id')||{}).innerText || ''")
  if (!grepl(token, shown)) return(paste("loaded, but page shows", shown))
  # download the retrieved session and verify its contents again
  js(b, "document.getElementById('save_session').click(); true")
  wait_for(b, "!!document.querySelector('#ok_download') && document.querySelector('#ok_download').getAttribute('href') !== ''", 60)
  Sys.sleep(1)
  b64 <- js(b, "fetch(document.getElementById('ok_download').href).then(r => r.arrayBuffer()).then(buf => {
      let s = ''; const bytes = new Uint8Array(buf);
      for (let i = 0; i < bytes.length; i += 32768) s += String.fromCharCode.apply(null, bytes.subarray(i, i + 32768));
      return btoa(s); })", await = TRUE)
  zip_file <- file.path(out_dir, paste0(case, "_", token, ".zip"))
  writeBin(base64_dec(b64), zip_file)
  res <- system2("Rscript", c("verify_import.R", "zip", case, zip_file, "retrieved"), stdout = TRUE, stderr = TRUE)
  if (any(grepl("PASS", res))) "retrieved, contents PASS" else paste("retrieved, contents FAIL:", paste(tail(res, 3), collapse = " "))
}

for (i in todo) {
  message("== ", tokens$case[i], " (token ", tokens$token[i], ")")
  r <- tryCatch(retrieve(tokens$token[i], tokens$case[i], tokens$server[i]),
                error = function(e) paste("script error:", conditionMessage(e)))
  message("   ", r)
  tokens$retrieved_ok[i] <- startsWith(r, "retrieved, contents PASS")
  tokens$last_checked[i] <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "-", r)
  write.csv(tokens, tok_file, row.names = FALSE)
  Sys.sleep(5)
}
print(tokens[todo, c("case", "token", "retrieved_ok")])
