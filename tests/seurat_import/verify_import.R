# Check that scStudio imported a Seurat test object without changing its counts or metadata.
#
# Usage (from this folder):
#   Rscript verify_import.R local                 # run scStudio's load_srt + merge_matrices in this R
#   Rscript verify_import.R zip <case> <file.zip> [label]  # check a session downloaded from scStudio
#                                                 # (results go to results/<label>_results.csv, default zip)
#
# Checks for each case, against truth/<case>.rds:
#   - the import succeeded (or failed with a readable error, where that is acceptable)
#   - same number of cells, every original barcode present exactly once
#   - same gene set (after scStudio's documented "." -> "-" rename of gene names)
#   - identical count values for every gene and cell, matched through the barcodes
#   - every original metadata column present, with identical values per cell
# Writes results/<mode>_results.csv.

suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "local"
dir.create("results", showWarnings = FALSE)

scstudio_gene_names <- function(x) gsub("\\.", "-", x)   # same rename as merge_matrices()

check_case <- function(case, raw, metadata, error = NULL) {
  truth <- readRDS(file.path("truth", paste0(case, ".rds")))
  res <- data.frame(case = case, expected = truth$expect, imported = is.null(error),
                    n_cells = NA, cells_ok = NA, genes_ok = NA, counts_ok = NA,
                    metadata_ok = NA, result = NA, detail = "")
  if (!is.null(error)) {
    res$detail <- error
    res$result <- if (truth$expect == "import_or_clear_error") "PASS (clear error)" else "FAIL"
    return(res)
  }
  raw <- as(as.matrix(raw), "CsparseMatrix")
  # scStudio replaces barcodes with its own cell IDs; metadata keeps the mapping
  barcodes <- metadata$barcodes[match(colnames(raw), metadata$cell_id)]
  res$n_cells <- ncol(raw)
  res$cells_ok <- !anyNA(barcodes) && !anyDuplicated(barcodes) &&
                  setequal(barcodes, colnames(truth$counts))
  t_counts <- truth$counts
  rownames(t_counts) <- scstudio_gene_names(rownames(t_counts))
  res$genes_ok <- setequal(rownames(raw), rownames(t_counts)) &&
                  nrow(raw) == nrow(t_counts)
  problems <- character()
  if (res$cells_ok && res$genes_ok) {
    expected <- t_counts[rownames(raw), barcodes]
    diff <- raw - expected
    n_diff <- sum(diff != 0)
    res$counts_ok <- n_diff == 0
    if (n_diff) problems <- c(problems, sprintf(
      "%d count values differ (total imported %.0f vs original %.0f)",
      n_diff, sum(raw), sum(expected)))
  } else {
    res$counts_ok <- FALSE
    if (!res$cells_ok) problems <- c(problems, sprintf("cells: %d imported vs %d original",
                                                       ncol(raw), ncol(truth$counts)))
    if (!res$genes_ok) problems <- c(problems, sprintf("genes: %d imported vs %d original",
                                                       nrow(raw), nrow(t_counts)))
  }
  # metadata: compare original columns per barcode (orig.ident is set by scStudio on purpose)
  t_meta <- truth$metadata
  cols <- setdiff(colnames(t_meta), "orig.ident")
  missing <- setdiff(cols, colnames(metadata))
  m <- metadata[match(rownames(t_meta), metadata$barcodes), , drop = FALSE]
  differ <- Filter(function(cl) !identical(as.character(m[[cl]]), as.character(t_meta[[cl]])),
                   intersect(cols, colnames(metadata)))
  res$metadata_ok <- !length(missing) && !length(differ)
  if (length(missing)) problems <- c(problems, paste("metadata columns missing:",
                                                     paste(missing, collapse = ", ")))
  if (length(differ)) problems <- c(problems, paste("metadata values differ:",
                                                    paste(differ, collapse = ", ")))
  # known issue to report, not a failure of the counts: 'dataset' should be the upload name
  if ("dataset" %in% colnames(metadata) && identical(metadata$dataset, metadata$barcodes))
    problems <- c(problems, "note: metadata$dataset holds barcodes, not the dataset name")
  res$detail <- paste(problems, collapse = "; ")
  res$result <- if (res$cells_ok && res$genes_ok && res$counts_ok && res$metadata_ok) "PASS" else "FAIL"
  res
}

cases <- sub("\\.rds$", "", list.files("truth", "\\.rds$"))

if (mode == "local") {
  suppressPackageStartupMessages({ library(Seurat); library(stringi); library(stringr) })
  app_dir <- normalizePath("../../select-data")
  env <- new.env()
  invisible(capture.output(sys.source(file.path(app_dir, "tab_SELECTDATA/server.R"), envir = env)))
  results <- lapply(cases, function(case) {
    out <- tryCatch({
      invisible(capture.output({
        temp <- env$load_srt(list(datapath = file.path("inputs", paste0(case, ".rds"))), "test")
        merged <- env$merge_matrices(list(test = temp[[1]]))   # as in app.R "add samples"
      }))
      list(raw = merged[[1]], metadata = temp[[2]])
    }, error = function(e) list(error = conditionMessage(e)))
    check_case(case, out$raw, out$metadata, out$error)
  })
  env_note <- sprintf("R %s; Seurat %s; SeuratObject %s", getRversion(),
                      packageVersion("Seurat"), packageVersion("SeuratObject"))
} else if (mode == "zip") {
  case <- args[2]; zip_file <- args[3]
  ex <- tempfile("session_"); unzip(zip_file, exdir = ex)
  cm <- list.files(ex, "^countMatrices\\.rds$", recursive = TRUE, full.names = TRUE)
  md <- list.files(ex, "^metadata\\.rds$", recursive = TRUE, full.names = TRUE)
  stopifnot(length(cm) == 1, length(md) == 1)
  results <- list(check_case(case, readRDS(cm)$rawCountMatrix, readRDS(md)))
  env_note <- paste("session export", basename(zip_file))
} else stop("mode must be 'local' or 'zip'")

results <- do.call(rbind, results)
results$environment <- env_note
label <- if (mode == "zip" && length(args) >= 4) args[4] else mode   # e.g. "retrieved"
out_file <- file.path("results", paste0(label, "_results.csv"))
if (mode == "zip" && file.exists(out_file)) {
  old <- read.csv(out_file)
  results <- rbind(old[old$case != results$case, ], results)
}
write.csv(results, out_file, row.names = FALSE)
print(results[, c("case", "result", "n_cells", "detail")], right = FALSE)
