# Run a full scStudio workflow through a real (headless) Chrome and log when each step starts
# and ends, for the runtime benchmark (reviewer comment 1).
#
#   import (Data) -> [QC gene filter (Quality control), with --qc_min_cells] -> scran normalization (Normalization) -> variable genes + PCA + UMAP
#   (Dimensionality reduction) -> graph clustering (Clustering) -> differential expression
#   (DEA) -> SCTransform normalization (Normalization; run last so its extra matrix does not
#   enlarge the session loaded by the other steps)
#
# Usage (from this folder):
#   Rscript run_workflow.R <seurat.rds> <label> [--condition=age --group1=aged_25mo --group2=young_3mo]
#                          [--token=<existing session token>: skip import, continue that session]
#                          [--qc_min_cells=N: add the QC gene filter after import, keeping genes expressed in > N cells]
#                          [--server=https://.../app_direct_i | http://localhost:3838/] [--steps=import,scran,...]
# Output (appended): results/steps.csv   one row per step: label, step, module, token,
#                    start/end time (UTC, from the browser), seconds, outcome, messages shown
#                    results/workflow_tokens.csv   the session token of every run (sessions are kept)
#                    results/screens/<label>_<step>.png
#
# Background jobs (PCA, UMAP, DEA) are only picked up by the app every 30 s, so their browser
# end times are rounded up to that; exact end times come from the server's memory/CPU log.

suppressPackageStartupMessages({ library(chromote); library(jsonlite) })

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1]) else default
}
rds <- normalizePath(args[1]); label <- args[2]
server <- opt("server", "https://compbio.imm.medicina.ulisboa.pt/app_direct_i")
condition <- opt("condition", "age"); group1 <- opt("group1", "aged_25mo"); group2 <- opt("group2", "young_3mo")
resume_token <- opt("token", NA)   # skip import and continue an existing session
qc_min_cells <- opt("qc_min_cells", NA)   # QC gene filter: keep genes expressed in more than this many cells
steps_to_run <- strsplit(opt("steps", paste0("import,", if (!is.na(qc_min_cells)) "qc_genes,", "scran,hvg,pca,umap,clustering,dea,sct")), ",")[[1]]
step_timeout <- as.numeric(opt("timeout", 6 * 3600))     # per step, seconds
# a ShinyProxy server (one URL per module) or one local module container (README "Running the
# App with Docker"; run_local.sh starts the right module before each step): --server=http://localhost:3838/
local_mode <- grepl("^http://(localhost|127\\.0\\.0\\.1)", server)
module_url <- function(id) if (local_mode) server else sprintf("%s/scStudio_%s/_/", server, id)

dir.create("results/screens", recursive = TRUE, showWarnings = FALSE)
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
log_step <- function(step, module, token, start, end, outcome, msg = "") {
  row <- data.frame(label = label, input = basename(rds), step = step, module = module, token = token,
                    start_utc = start, end_utc = end,
                    seconds = round(as.numeric(difftime(as.POSIXct(end, "UTC", "%Y-%m-%dT%H:%M:%OS"),
                                                        as.POSIXct(start, "UTC", "%Y-%m-%dT%H:%M:%OS"),
                                                        units = "secs")), 1),
                    outcome = outcome, messages = gsub("[\r\n,]+", " ", msg))
  f <- "results/steps.csv"
  write.table(row, f, sep = ",", row.names = FALSE, col.names = !file.exists(f), append = file.exists(f))
  message(sprintf("  %-11s %-8s %7.1fs  %s", step, outcome, row$seconds, substr(row$messages, 1, 80)))
  outcome == "ok"
}
# run one step: f() starts it, done_js says when it is finished (or wait for idle if NULL)
run_step <- function(b, step, module, token, f, done_js = NULL, fail_js = NULL) {
  start <- now()
  ok <- tryCatch({
    f()
    fail_js <- if (is.null(fail_js)) disconnected_js else sprintf("(%s) || %s", fail_js, disconnected_js)
    if (is.null(done_js)) { Sys.sleep(2); wait_idle(b, step_timeout) }
    else wait_for(b, sprintf("(%s) || (%s)", done_js, fail_js), step_timeout, every = 2)
  }, error = function(e) { attr(start, "err") <<- conditionMessage(e); FALSE })
  end <- now()
  failed <- isTRUE(tryCatch(js(b, if (is.null(fail_js)) disconnected_js else sprintf("(%s) || %s", fail_js, disconnected_js)), error = function(e) FALSE))
  if (failed && isTRUE(tryCatch(js(b, disconnected_js), error = function(e) FALSE)))
    attr(start, "err") <- "app session disconnected (server error or container stopped)"
  if (ok && !is.null(done_js)) ok <- isTRUE(tryCatch(js(b, done_js), error = function(e) FALSE))
  try(b$screenshot(file.path("results/screens", paste0(label, "_", step, ".png"))), silent = TRUE)
  log_step(step, module, token, start, end,
           if (ok && !failed) "ok" else if (!ok && is.null(attr(start, "err"))) "timeout/fail" else "error",
           paste(attr(start, "err"), notes(b)))
}

# ---- workflow ------------------------------------------------------------------------------------
message("== ", label, " (", basename(rds), ")")
token <- NA

# 0. import: upload the Seurat object, Load, Add samples (saves the session)
if (!is.na(resume_token)) { token <- resume_token; message("resuming session ", token) } else {
b <- open_module("DATA")
token <- sub("Session token: ", "", js(b, "(document.getElementById('session_id')||{}).innerText || ''"))
set_text(b, "upload_id", label)
start <- now()
doc <- b$DOM$getDocument()
b$DOM$setFileInputFiles(files = list(rds), nodeId = b$DOM$querySelector(doc$root$nodeId, "input#seurat_upload")$nodeId)
up_ok <- wait_for(b, "(document.querySelector('#seurat_upload_progress .progress-bar')||{}).innerText === 'Upload complete'", 3600)
log_step("upload", "DATA", token, start, now(), if (up_ok) "ok" else "timeout/fail", notes(b))
ok <- up_ok && run_step(b, "import", "DATA", token, function() click(b, "view_upload"),
                        done_js = has_option("selectCountMatrices", label))
ok <- ok && run_step(b, "add_samples", "DATA", token, function() click(b, "kickoff"),
                     done_js = "Array.from(document.querySelectorAll('.shiny-notification-content-text')).some(e => e.innerText.includes('Dataset ready for analysis'))")
b$close()
tok_file <- "results/workflow_tokens.csv"
write.table(data.frame(label = label, input = basename(rds), token = token, server = server, created_utc = now()),
            tok_file, sep = ",", row.names = FALSE, col.names = !file.exists(tok_file), append = file.exists(tok_file))
if (!ok) stop("import failed; stopping this workflow")
}

# 0b. QC gene filter (QC module, Genes tab, "Remove features"): keep genes with total counts > 0
#     and expressed in more than --qc_min_cells cells; removes the other genes from every matrix
if ("qc_genes" %in% steps_to_run && !is.na(qc_min_cells)) {
  b <- open_module("QC"); load_token(b, token); show_tab(b, "Genes")
  set_text(b, "select_nr_counts", "0"); set_text(b, "select_nr_cells", qc_min_cells)
  ok <- run_step(b, "qc_genes", "QC", token, function() {
    click(b, "remove_features")
    if (!wait_for(b, "!!document.getElementById('ok_remove_genes')", 60)) stop("remove-genes dialog did not open")
    Sys.sleep(1); click(b, "ok_remove_genes")
  }, done_js = "Array.from(document.querySelectorAll('.shiny-notification-content-text')).some(e => e.innerText.includes('Successfully removed'))")
  b$close(); if (!ok) stop("QC gene filter failed; stopping")
}

# 1. scran normalization
if ("scran" %in% steps_to_run) {
  b <- open_module("NORM"); load_token(b, token); show_tab(b, "Depth Normalization")
  set_select(b, "norm_method", "scran"); set_text(b, "norm_mat_name", "scran")
  ok <- run_step(b, "scran", "NORM", token, function() click(b, "run_normalization"),
                 done_js = paste(has_option("select_matrix_depth", "scran"), "&&", idle_js))
  b$close(); if (!ok) stop("scran failed; stopping")
}

# 2. variable genes, PCA, UMAP (one module session)
if (any(c("hvg", "pca", "umap") %in% steps_to_run)) {
  b <- open_module("DIMRED"); load_token(b, token); show_tab(b, "Feature Selection")
  set_select(b, "select_matrix_fselect", "scran"); set_text(b, "hvgs_id", "hvg")
  ok <- run_step(b, "hvg", "DIMRED", token, function() {
    click(b, "run_fs"); Sys.sleep(2); wait_idle(b, step_timeout)
    set_text(b, "top_hvg", "1000"); click(b, "subset_features")
  }, done_js = has_option("select_features", "hvg"))
  if (ok) {
    show_tab(b, "PCA")
    set_select(b, "select_matrix_PCA", "scran"); set_select(b, "select_features", "hvg")
    set_radio(b, "do_scaling", "FALSE"); set_text(b, "pca_id", "pca")
    ok <- run_step(b, "pca", "DIMRED", token, function() click(b, "run_pca"),
                   done_js = has_option("choose_pca", "pca"))
  }
  if (ok) {
    show_tab(b, "UMAP")
    set_radio(b, "genesvspcs_umap", "PCs")
    wait_for(b, has_option("select_umap_pcs", "pca"), 120)
    set_select(b, "select_umap_pcs", "pca"); set_text(b, "ncomponents_umap", "25"); set_text(b, "umap_id", "umap")
    ok <- run_step(b, "umap", "DIMRED", token, function() click(b, "run_umap"),
                   done_js = has_option("choose_umap1", "umap"))
  }
  b$close(); if (!ok) stop("dimensionality reduction failed; stopping")
}

# 3. graph-based clustering (all 20 resolutions)
if ("clustering" %in% steps_to_run) {
  b <- open_module("CLUSTER"); load_token(b, token)
  set_radio(b, "genesvspcs_cgraph", "PCs")
  wait_for(b, has_option("select_pcs_cgraph", "pca"), 120)
  set_select(b, "select_pcs_cgraph", "pca"); set_text(b, "ncomponents_cgraph", "25"); set_text(b, "cgraph_id", "graph")
  ok <- run_step(b, "clustering", "CLUSTER", token, function() click(b, "run_cgraph"),
                 done_js = paste(has_option("select_clustering_analysis", "graph"), "&&", idle_js))
  b$close(); if (!ok) stop("clustering failed; stopping")
}

# 4. differential expression (MAST, the default)
if ("dea" %in% steps_to_run) {
  b <- open_module("DEA"); load_token(b, token)
  set_select(b, "select_matrix_dea", "scran")
  set_select(b, "dea_condition", condition)
  wait_for(b, has_option("dea_group1", group1), 120)
  set_select(b, "dea_group1", group1); set_select(b, "dea_group2", group2)
  set_select(b, "select_method_dea", "MAST"); set_text(b, "dea_id", "dea")
  ok <- run_step(b, "dea", "DEA", token, function() click(b, "run_dea"),
                 done_js = has_option("select_dea", "dea_MAST"))   # results are stored as <id>_<method>
  b$close()
}

# 5. SCTransform normalization
if ("sct" %in% steps_to_run) {
  b <- open_module("NORM"); load_token(b, token); show_tab(b, "Depth Normalization")
  set_select(b, "norm_method", "SCTransform"); set_text(b, "norm_mat_name", "sct")
  run_step(b, "sct", "NORM", token, function() click(b, "run_normalization"),
           done_js = paste(has_option("select_matrix_depth", "sct"), "&&", idle_js))
  b$close()
}
message("done: ", label, " token ", token)
