# Apply scStudio's QC gene filter (QC module, Genes tab, "Remove features") before upload, for the
# subsets whose full gene set would exceed the public server's upload size limit.
# Same rule as the app (qc/tab_QC_GENES/server.R calculate_gene_qc and qc/app.R ok_remove_genes):
#   keep genes with total counts > min_counts AND number of cells with counts > 0 > min_cells,
#   where min_cells = round(fraction * number of cells) (5% -> 1,250 cells at 25,000 cells).
#
# Usage: Rscript prefilter_genes.R <subset.rds> [fraction = 0.05] [min_counts = 0]
# Output: <subset>_qc<percent>.rds next to the input (xz compressed); one line appended to
#         prefiltered.csv in the same folder (cells, genes before/after, threshold, size, md5).

suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
args <- commandArgs(trailingOnly = TRUE)
f <- args[1]
fraction <- if (length(args) > 1) as.numeric(args[2]) else 0.05
min_counts <- if (length(args) > 2) as.numeric(args[3]) else 0

obj <- readRDS(f)
m <- LayerData(obj, assay = "RNA", layer = "counts")
min_cells <- round(fraction * ncol(m))
keep <- Matrix::rowSums(m) > min_counts & Matrix::rowSums(m > 0) > min_cells
out_obj <- CreateSeuratObject(m[keep, ], meta.data = obj[[]][, setdiff(colnames(obj[[]]),
                              c("orig.ident", "nCount_RNA", "nFeature_RNA")), drop = FALSE],
                              project = "GSE279741")
out <- sub("(_xz)?\\.rds$", sprintf("_qc%g.rds", 100 * fraction), f)
saveRDS(out_obj, out, compress = "xz")

row <- data.frame(file = basename(out), source = basename(f), cells = ncol(m), genes_before = nrow(m),
                  genes_after = sum(keep), min_cells = min_cells, min_counts = min_counts,
                  size_MB = round(file.size(out) / 1e6), md5 = unname(tools::md5sum(out)))
log <- file.path(dirname(f), "prefiltered.csv")
write.table(row, log, sep = ",", row.names = FALSE, col.names = !file.exists(log), append = file.exists(log))
print(row)
