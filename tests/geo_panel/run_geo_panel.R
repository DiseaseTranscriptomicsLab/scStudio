# GEO ingestion test panel: import public GEO series through scStudio's Data
# module exactly as a user would (GEO ID -> Load -> Add samples), one accession at a time, and
# record what happened.
#
# By default only "Load" is run (download, workflow choice, per-sample matrices, cell metadata);
# nothing is saved on the server. --build also runs "Add samples", which builds and saves a session.
#
# Usage (from this folder): Rscript run_geo_panel.R <GSE id> [<GSE id> ...] [--build] [--keep]
#                             [--server=https://.../app_direct_i | http://localhost:3838/]
#                             [--timeout=seconds per accession, default 3 h]
# Output (appended): results/geo_panel.csv   one row per accession: token, load outcome and time,
#                                            samples loaded, metadata columns, session build outcome
#                                            and time, merged cells x genes, message shown
#                    results/<GSE>_samples.csv   per-sample genes x cells as the app lists them
#                    results/<GSE>_metadata_columns.txt, results/screens/<GSE>_*.png
# Each test session is deleted afterwards with the Data module's "Delete session" (column
# deleted in geo_panel.csv); --keep keeps them.
#   Rscript run_geo_panel.R --delete_tokens=<token>,<token>   only delete those sessions

suppressPackageStartupMessages({ library(chromote); library(jsonlite) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1]) else default
}
ids <- grep("^--", args, value = TRUE, invert = TRUE)
server <- opt("server", "https://compbio.imm.medicina.ulisboa.pt/app_direct_i")
timeout <- as.numeric(opt("timeout", 3 * 3600))
keep <- "--keep" %in% args
build <- "--build" %in% args             # also run "Add samples" (builds and saves a session)
delete_tokens <- opt("delete_tokens", NA)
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

open_data <- function() {
  b <- ChromoteSession$new(width = 1500, height = 1100)
  b$Page$navigate(url, wait_ = FALSE)
  if (!wait_for(b, "!!window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && !!document.getElementById('GEO_id')", 300))
    stop("Data module did not load")
  Sys.sleep(3); b
}
delete_current <- function(b) {          # Data module: Delete session -> Proceed
  isTRUE(tryCatch({
    if (isTRUE(js(b, disconnected_js))) return(FALSE)
    js(b, "document.getElementById('delete_session').click(); true")
    if (!wait_for(b, "!!document.getElementById('ok_delete_session')", 30)) return(FALSE)
    Sys.sleep(1); js(b, "document.getElementById('ok_delete_session').click(); true"); Sys.sleep(3); TRUE
  }, error = function(e) FALSE))
}
delete_token <- function(token) {        # load a saved session by token, then delete it
  b <- open_data(); on.exit(b$close())
  js(b, "document.getElementById('upload_session').click(); true")
  if (!wait_for(b, "!!document.getElementById('upload_token')", 60)) return(FALSE)
  Sys.sleep(1)
  js(b, sprintf("var e = document.getElementById('upload_token'); e.value = '%s'; $(e).trigger('change'); true", token))
  Sys.sleep(1); js(b, "document.getElementById('ok_upload_session').click(); true")
  if (!wait_for(b, sprintf("(document.getElementById('session_id')||{}).innerText.includes('%s')", token), 600)) return(FALSE)
  wait_for(b, idle_js, 3600, every = 5); Sys.sleep(2)
  delete_current(b)
}
if (!is.na(delete_tokens)) {
  for (tk in strsplit(delete_tokens, ",")[[1]]) message(tk, " deleted: ", delete_token(tk))
  quit(save = "no")
}

log_row <- function(row) {
  f <- "results/geo_panel.csv"
  write.table(row, f, sep = ",", row.names = FALSE, col.names = !file.exists(f), append = file.exists(f))
}

for (gse in ids) {
  message("== ", gse)
  b <- tryCatch(open_data(), error = function(e) NULL)
  if (is.null(b)) { message("  Data module did not load; skipping"); next }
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
  timed_out <- !disconnected && !isTRUE(js(b, idle_js))
  msg_load <- if (disconnected) "app session disconnected" else if (timed_out) sprintf("timed out after %d s", timeout) else js(b, notes_js)
  samples <- if (disconnected) character(0) else unlist(js(b, options_js("selectCountMatrices")))
  samples <- samples[nzchar(samples)]
  load_ok <- !disconnected && !timed_out && length(samples) > 0 && !grepl("Download failed", msg_load)
  try(b$screenshot(file.path("results/screens", paste0(gse, "_load.png"))), silent = TRUE)
  message(sprintf("  load: %s in %.0f s, %d datasets; %s", if (load_ok) "ok" else "FAILED",
                  secs(t0, t1), length(samples), msg_load))

  meta_cols <- character(0); meta_cells <- NA; sample_cells <- NA; sample_genes <- NA; build_ok <- NA; t2 <- t3 <- NA; msg_build <- ""; merged <- c(NA, NA)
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
    meta_cols <- as.character(unlist(js(b, options_js("subsetMetadata"))))
    writeLines(meta_cols, file.path("results", paste0(gse, "_metadata_columns.txt")))
    # metadata preview (first rows) and the number of cells it covers ("Showing 1 to 5 of N entries")
    mp <- js(b, table_js("metadata_preview"))
    if (length(mp) > 1) {
      hdr <- unlist(mp[[1]]); body <- do.call(rbind, lapply(mp[-1], unlist))
      if (!is.null(body) && ncol(body) == length(hdr)) {
        df <- as.data.frame(body, stringsAsFactors = FALSE); colnames(df) <- hdr
        write.csv(df, file.path("results", paste0(gse, "_metadata_preview.csv")), row.names = FALSE)
      }
    }
    info <- js(b, "(document.querySelector('#metadata_preview .dataTables_info')||{}).innerText || ''")
    meta_cells <- suppressWarnings(as.numeric(gsub(",", "", sub(".* of ([0-9,]+) entries.*", "\\1", info))))
    samp <- tryCatch(read.csv(file.path("results", paste0(gse, "_samples.csv"))), error = function(e) NULL)
    sample_cells <- if (!is.null(samp) && "number_cells" %in% names(samp)) sum(samp$number_cells) else NA
    sample_genes <- if (!is.null(samp) && "number_features" %in% names(samp)) paste(range(samp$number_features), collapse = "-") else NA
  }
  if (load_ok && build) {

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
                     cells_listed = sample_cells, genes_per_sample = sample_genes, metadata_cells = meta_cells,
                     n_metadata_columns = length(meta_cols), metadata_columns = paste(meta_cols, collapse = ";"),
                     build_ok = build_ok, build_seconds = if (is.na(t2)) NA else secs(t2, t3),
                     merged_genes = merged[1], merged_cells = merged[2],
                     deleted = if (keep || !build) NA else delete_current(b),
                     messages = gsub("[\r\n,]+", " ", paste(msg_load, msg_build))))
  try(b$close(), silent = TRUE)
}
