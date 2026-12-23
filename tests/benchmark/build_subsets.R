# Build the benchmark inputs for reviewer comment 1 from GSE279741 (Sousa et al. 2024, case study 2).
#
# Input : the 8 per-sample Cell Ranger matrices from GEO (GSE279741_RAW.tar, unpacked), i.e.
#         GSM*_{barcodes,features,matrix}.{tsv,mtx}.gz
# Output: <out_dir>/GSE279741_<n>cells.rds  Seurat objects (raw counts + sample metadata), nested
#         random subsets stratified by sample, fixed seed; plus subsets.csv (sizes, md5).
#         Files that already exist are not rewritten (their md5 stays valid). New files are saved
#         with xz compression: the public server rejects uploads somewhere between 57 and 114 MB.
#
# Usage: Rscript build_subsets.R <raw_dir> <out_dir>

suppressPackageStartupMessages({ library(Matrix); library(Seurat) })
args <- commandArgs(trailingOnly = TRUE)
raw_dir <- args[1]; out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sizes <- c(1000, 2500, 5000, 10000, 15000, 20000, 25000, 30000, 40000, 50000)   # plus the full dataset (1000, 2500, 15000, 25000, 30000, 50000 added after the first build)
set.seed(20261223)

samples <- sub("_barcodes\\.tsv\\.gz$", "", list.files(raw_dir, "_barcodes\\.tsv\\.gz$"))
mats <- lapply(samples, function(s) {
  m <- readMM(file.path(raw_dir, paste0(s, "_matrix.mtx.gz")))
  f <- read.delim(file.path(raw_dir, paste0(s, "_features.tsv.gz")), header = FALSE)
  b <- read.delim(file.path(raw_dir, paste0(s, "_barcodes.tsv.gz")), header = FALSE)
  dimnames(m) <- list(f$V1, paste0(sub("^GSM[0-9]+_", "", s), "_", b$V1))   # Ensembl IDs: unique
  as(m, "CsparseMatrix")
})
genes <- read.delim(file.path(raw_dir, paste0(samples[1], "_features.tsv.gz")), header = FALSE)
stopifnot(all(vapply(mats, function(m) identical(rownames(m), genes$V1), TRUE)))
counts <- do.call(cbind, mats); rm(mats); gc()
# gene symbols as row names (what users see), made unique as Seurat would
rownames(counts) <- make.unique(genes$V2)

sample_id <- sub("_.*", "", colnames(counts))
meta <- data.frame(sample = sample_id,
                   age = ifelse(grepl("^yg", sample_id), "young_3mo", "aged_25mo"),
                   days_post_injury = sub("^(yg|old)", "", sample_id),
                   row.names = colnames(counts))
message(ncol(counts), " cells x ", nrow(counts), " genes")

# nested, sample-stratified random order: the first n cells of 'ord' are the n-cell subset
ord <- unlist(lapply(split(seq_len(ncol(counts)), sample_id), function(i) i[sample.int(length(i))]))
ord <- ord[order(ave(seq_along(ord), sample_id[ord], FUN = function(i) seq_along(i) / length(i)))]

info <- list()
for (n in c(sizes, ncol(counts))) {
  keep <- sort(ord[seq_len(n)])
  m <- counts[, keep]
  m <- m[Matrix::rowSums(m) > 0, ]               # drop genes with no counts in this subset
  obj <- CreateSeuratObject(m, meta.data = meta[keep, ], project = "GSE279741")
  f <- file.path(out_dir, sprintf("GSE279741_%dcells.rds", n))
  if (!file.exists(f)) saveRDS(obj, f, compress = "xz") else message("kept existing ", f)
  info[[length(info) + 1]] <- data.frame(file = basename(f), cells = ncol(m), genes = nrow(m),
    nonzero = length(m@x), dense_copy_GB = round(nrow(m) * ncol(m) * 8 / 1e9, 1),
    size_MB = round(file.size(f) / 1e6), md5 = unname(tools::md5sum(f)),
    cells_per_sample = paste(names(table(meta[keep, "sample"])), table(meta[keep, "sample"]), sep = ":", collapse = " "))
  message("saved ", f)
  rm(obj, m); gc()
}
info <- do.call(rbind, info)
info$built_with <- sprintf("R %s; Seurat %s; SeuratObject %s", getRversion(),
                           packageVersion("Seurat"), packageVersion("SeuratObject"))
write.csv(info, file.path(out_dir, "subsets.csv"), row.names = FALSE)
print(info[, 1:6])
