# Keep only the top variable genes of a subset, for runs whose full gene set would not fit the public
# server's memory or upload limit. Genes are chosen with the rule of scStudio's feature-selection tab
# (dimred/tab_FEATURE_SELECTION/server.R): scran modelGeneVar, genes ranked by biological variance,
# keeping those with FDR <= 0.05. Before modelGeneVar, counts are log-normalized with library-size
# factors (as scuttle logNormCounts).
#
# Two steps, because scran runs in the scStudio dimensionality-reduction image (scran 1.22.1, the
# version the app uses), which cannot read Seurat v5 objects:
#   1. Rscript hvg_subset.R extract <subset.rds> <work_dir>
#        writes <work_dir>/counts.rds (genes x cells dgCMatrix) and meta.rds
#   2. docker run --rm -v <work_dir>:/work --entrypoint Rscript martabica/scstudio-dimred:1.1 \
#        /work/hvg_subset.R select /work <n_genes>
#        writes <work_dir>/hvgs.csv (top genes, modelGeneVar statistics)
#   3. Rscript hvg_subset.R build <subset.rds> <work_dir> <n_genes>
#        writes <subset>_hvg<n>.rds next to the input (xz compressed) and appends to prefiltered.csv

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]

if (mode == "extract") {
  suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
  obj <- readRDS(args[2]); dir.create(args[3], showWarnings = FALSE)
  saveRDS(LayerData(obj, assay = "RNA", layer = "counts"), file.path(args[3], "counts.rds"), compress = FALSE)
  saveRDS(obj[[]], file.path(args[3], "meta.rds"))
}

if (mode == "select") {
  suppressPackageStartupMessages({ library(Matrix); library(SingleCellExperiment); library(scuttle); library(scran) })
  n <- as.integer(args[3])
  m <- readRDS(file.path(args[2], "counts.rds"))
  # log-normalize in place (same values as scuttle::logNormCounts with library-size factors), so that
  # only one copy of the matrix is held in memory
  sf <- librarySizeFactors(m)
  m@x <- log2(m@x / rep(sf, diff(m@p)) + 1); gc()
  hvg <- as.data.frame(modelGeneVar(m))
  hvg <- hvg[order(hvg$bio, decreasing = TRUE), ]
  top <- head(hvg[hvg$FDR <= 0.05, ], n)
  write.csv(cbind(gene = rownames(top), top), file.path(args[2], "hvgs.csv"), row.names = FALSE)
  cat(nrow(hvg), "genes modelled;", sum(hvg$FDR <= 0.05), "with FDR <= 0.05;", nrow(top), "kept\n")
}

if (mode == "build") {
  suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
  f <- args[2]; work <- args[3]; n <- as.integer(args[4])
  m <- readRDS(file.path(work, "counts.rds")); meta <- readRDS(file.path(work, "meta.rds"))
  genes <- read.csv(file.path(work, "hvgs.csv"))$gene
  out_obj <- CreateSeuratObject(m[genes, ], meta.data = meta[, setdiff(colnames(meta),
                                c("orig.ident", "nCount_RNA", "nFeature_RNA")), drop = FALSE],
                                project = "GSE279741")
  out <- sub("(_xz)?\\.rds$", sprintf("_hvg%d.rds", n), f)
  saveRDS(out_obj, out, compress = "xz")
  row <- data.frame(file = basename(out), source = basename(f), cells = ncol(m), genes_before = nrow(m),
                    genes_after = length(genes), min_cells = NA, min_counts = NA,
                    size_MB = round(file.size(out) / 1e6), md5 = unname(tools::md5sum(out)))
  log <- file.path(dirname(f), "prefiltered.csv")
  write.table(row, log, sep = ",", row.names = FALSE, col.names = !file.exists(log), append = file.exists(log))
  print(row)
}
