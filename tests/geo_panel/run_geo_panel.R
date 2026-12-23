# GEO ingestion test panel (reviewer comment 4): import public GEO series through scStudio's Data
# module exactly as a user would (GEO ID -> Load -> Add samples), one accession at a time, and
# record what happened.
#
# Usage (from this folder): Rscript run_geo_panel.R <GSE id> [<GSE id> ...]
#                             [--server=https://.../app_direct_i | http://localhost:3838/]
#                             [--timeout=seconds per accession, default 3 h]
# Output (appended): results/geo_panel.csv   one row per accession: token, load outcome and time,
#                                            samples loaded, metadata columns, session build outcome
#                                            and time, merged cells x genes, message shown
#                    results/<GSE>_samples.csv   per-sample genes x cells as the app lists them
#                    results/<GSE>_metadata_columns.txt, results/screens/<GSE>_*.png
# Sessions are kept (token in geo_panel.csv).

suppressPackageStartupMessages({ library(chromote); library(jsonlite) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1]) else default
}
ids <- grep("^--", args, value = TRUE, invert = TRUE)
server <- opt("server", "https://compbio.imm.medicina.ulisboa.pt/app_direct_i")
timeout <- as.numeric(opt("timeout", 3 * 3600))
local_mode <- grepl("^http://(localhost|127\\.0\\.0\\.1)", server)
url <- if (local_mode) server else sprintf("%s/scStudio_DATA/_/", server)
dir.create("results/screens", recursive = TRUE, showWarnings = FALSE)
now <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC")
secs <- function(a, b) round(as.numeric(difftime(as.POSIXct(b, "UTC", "%Y-%m-%dT%H:%M:%OS"),
                                                 as.POSIXct(a, "UTC", "%Y-%m-%dT%H:%M:%OS"), units = "secs")), 1)

js <- function(b, code) b$Runtime$evaluate(code, returnByValue = TRUE, timeout_ = 600)$result$value
wait_for <- function(b, code, timeout, every = 2) {
  t0 <- Sys.time()
  repeat {
    if (isTRUE(tryCatch(js(b, code), error = function(e) NULL))) return(TRUE)
    if (difftime(Sys.time(), t0, units = "secs") > timeout) return(FALSE)
    Sys.sleep(every)
  }
}
idle_js <- "document.querySelectorAll('.shiny-progress-notification, .shiny-progress').length === 0 && !document.documentElement.classList.contains('shiny-busy')"
disconnected_js <- "!!document.getElementById('shiny-disconnected-overlay')"
notes_js <- "Array.from(document.querySelectorAll('.shiny-notification-content-text, .shiny-notification-content')).map(e => e.innerText.trim()).filter((v,i,a) => v && a.indexOf(v) === i).join(' | ')"
options_js <- function(id) sprintf("(function(){ var s = $('#%s')[0]; if (!s) return []; if (s.selectize) return Object.keys(s.selectize.options); return Array.from(s.options).map(o => o.value); })()", id)
table_js <- function(id) sprintf("(function(){ var t = document.querySelector('#%s table.dataTable') || document.querySelector('#%s table'); if (!t) return []; return Array.from(t.querySelectorAll('tr')).map(r => Array.from(r.querySelectorAll('th,td')).map(c => c.innerText.trim())); })()", id, id)
select_all <- function(b, id) js(b, sprintf("(function(){ var s = $('#%s')[0]; var v = %s; if (s.selectize) s.selectize.setValue(v); else $(s).val(v).trigger('change'); return v.length; })()", id, options_js(id)))
show_all_rows <- function(b, id) js(b, sprintf("(function(){ var t = $('#%s table.dataTable'); if (t.length && $.fn.dataTable.isDataTable(t[0])) { t.DataTable().page.len(-1).draw(); return true; } return false; })()", id))

log_row <- function(row) {
  f <- "results/geo_panel.csv"
  write.table(row, f, sep = ",", row.names = FALSE, col.names = !file.exists(f), append = file.exists(f))
}

for (gse in ids) {
  message("== ", gse)
  b <- ChromoteSession$new(width = 1500, height = 1100)
  b$Page$navigate(url, wait_ = FALSE)
  if (!wait_for(b, "!!window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && !!document.getElementById('GEO_id')", 300))
    stop("Data module did not load")
  Sys.sleep(3)
  token <- sub("Session token: ", "", js(b, "(document.getElementById('session_id')||{}).innerText || ''"))

  # 1. GEO ID -> Load
  js(b, sprintf("var e = document.getElementById('GEO_id'); e.value = '%s'; $(e).trigger('change'); true", gse))
  Sys.sleep(1)
  t0 <- now()
  js(b, "document.getElementById('view_GEO').click(); true")
  Sys.sleep(5)
  wait_for(b, sprintf("(%s) || (%s)", idle_js, disconnected_js), timeout, every = 5)
  t1 <- now()
  disconnected <- isTRUE(js(b, disconnected_js))
  msg_load <- if (disconnected) "app session disconnected" else js(b, notes_js)
  samples <- if (disconnected) character(0) else unlist(js(b, options_js("selectCountMatrices")))
  samples <- samples[nzchar(samples)]
  load_ok <- !disconnected && length(samples) > 0 && !grepl("Download failed", msg_load)
  try(b$screenshot(file.path("results/screens", paste0(gse, "_load.png"))), silent = TRUE)
  message(sprintf("  load: %s in %.0f s, %d datasets; %s", if (load_ok) "ok" else "FAILED",
                  secs(t0, t1), length(samples), msg_load))

  meta_cols <- character(0); build_ok <- NA; t2 <- t3 <- NA; msg_build <- ""; merged <- c(NA, NA)
  if (load_ok) {
    show_all_rows(b, "sampleProperties"); Sys.sleep(2)
    tab <- js(b, table_js("sampleProperties"))
    if (length(tab) > 1) {
      hdr <- unlist(tab[[1]]); body <- do.call(rbind, lapply(tab[-1], unlist))
      if (!is.null(body) && ncol(body) == length(hdr)) {
        df <- as.data.frame(body, stringsAsFactors = FALSE); colnames(df) <- hdr
        write.csv(df, file.path("results", paste0(gse, "_samples.csv")), row.names = FALSE)
      }
    }
    meta_cols <- unlist(js(b, options_js("subsetMetadata")))
    writeLines(meta_cols, file.path("results", paste0(gse, "_metadata_columns.txt")))

    # 2. Add samples: every loaded dataset, every metadata column
    select_all(b, "selectCountMatrices"); select_all(b, "subsetMetadata"); Sys.sleep(2)
    t2 <- now()
    js(b, "document.getElementById('kickoff').click(); true")
    build_ok <- wait_for(b, sprintf("Array.from(document.querySelectorAll('.shiny-notification-content-text')).some(e => e.innerText.includes('Dataset ready for analysis')) || (%s)", disconnected_js), timeout, every = 5) &&
                !isTRUE(js(b, disconnected_js))
    t3 <- now()
    msg_build <- if (isTRUE(js(b, disconnected_js))) "app session disconnected" else js(b, notes_js)
    Sys.sleep(3)
    cp <- js(b, table_js("countMatricesProperties"))
    if (length(cp) > 1) { r <- unlist(cp[[2]]); merged <- suppressWarnings(as.numeric(gsub(",", "", r[2:3]))) }
    try(b$screenshot(file.path("results/screens", paste0(gse, "_session.png"))), silent = TRUE)
    message(sprintf("  add samples: %s in %.0f s; merged matrix (genes x cells) %s; %s", if (build_ok) "ok" else "FAILED",
                    secs(t2, t3), paste(merged, collapse = " x "), msg_build))
  }

  log_row(data.frame(gse = gse, token = token, server = server,
                     load_start_utc = t0, load_seconds = secs(t0, t1), load_ok = load_ok,
                     n_datasets = length(samples), datasets = paste(head(samples, 50), collapse = ";"),
                     n_metadata_columns = length(meta_cols),
                     build_ok = build_ok, build_seconds = if (is.na(t2)) NA else secs(t2, t3),
                     merged_genes = merged[1], merged_cells = merged[2],
                     messages = gsub("[\r\n,]+", " ", paste(msg_load, msg_build))))
  b$close()
}
