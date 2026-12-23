# Reference values read straight from an scStudio session, to check a converted .h5ad against
# (verify_anndata.py). Written as plain CSV so the check does not depend on the converter.
#
# Usage: Rscript session_truth.R <token folder> <out dir>
# Output: cells.csv (barcode, cell_id, metadata, per-cell sums of every matrix, clusters),
#         genes.csv (gene, per-gene sums of every matrix, variable-gene flags),
#         emb_<id>.csv (each PCA / UMAP, rows = barcodes), dea_<id>.csv, summary.csv

suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
src <- args[1]; out <- args[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
rd <- function(n) { f <- file.path(src, paste0(n, ".rds")); if (file.exists(f)) readRDS(f) else NULL }
meta <- rd("metadata"); mats <- rd("countMatrices"); dimred <- rd("dimred")
clusters <- rd("clusters"); hvgs <- rd("hvgs"); dea <- rd("dea")

cell_id <- meta$cell_id
cells <- data.frame(barcode = rownames(meta), meta, check.names = FALSE)
genes <- data.frame(gene = rownames(mats$rawCountMatrix))
for (n in names(mats)) {
  m <- mats[[n]][, cell_id]
  cells[[paste0("sum_", n)]] <- Matrix::colSums(m)
  cells[[paste0("nnz_", n)]] <- Matrix::colSums(m != 0)
  s <- Matrix::rowSums(m); genes[[paste0("sum_", n)]] <- unname(s[genes$gene])  # NA: gene not in matrix
}
for (a in names(clusters)) for (r in colnames(clusters[[a]]))
  cells[[paste0(a, "_", r)]] <- as.character(clusters[[a]][cell_id, r])
for (s in names(hvgs)) genes[[paste0("hvg_", s)]] <- genes$gene %in% hvgs[[s]]
write.csv(cells, file.path(out, "cells.csv"), row.names = FALSE)
write.csv(genes, file.path(out, "genes.csv"), row.names = FALSE)

for (k in c("pca", "umap")) for (id in names(dimred[[k]])) {
  e <- if (k == "pca") dimred[[k]][[id]]$x else dimred[[k]][[id]]
  e <- as.matrix(e[cell_id, ]); rownames(e) <- rownames(meta)
  write.csv(e, file.path(out, paste0("emb_", id, ".csv")))
}
for (id in names(dea)) write.csv(dea[[id]], file.path(out, paste0(if (startsWith(id, "dea_")) id else paste0("dea_", id), ".csv")), row.names = FALSE)
write.csv(data.frame(token = basename(normalizePath(src)), cells = nrow(meta), genes = nrow(genes),
                     matrices = paste(names(mats), collapse = ";"),
                     embeddings = paste(c(names(dimred$pca), names(dimred$umap)), collapse = ";")),
          file.path(out, "summary.csv"), row.names = FALSE)
message("wrote reference values to ", out)
