# Build the scStudio public analysis for the sustained-macrophage study (GEO GSE276345):
# raw counts from the GEO 10x files, restricted to the cells kept in the published Seurat object,
# plus that object's sample annotation, clusters (Louvain, resolutions 0.1-2) and PCA/t-SNE/UMAP.
#
# Usage: Rscript build_cs1_session.R <seurat.rds> <geo_dir> <out_dir>
#   seurat.rds  the published Seurat object; a copy without the expression matrices is enough
#               (see slim_rds.py: only meta.data and reductions are read here)
#   geo_dir     GSM*_Sample_<n>_{barcodes,features}.tsv.gz and _matrix.mtx.gz for samples 1-12
#   out_dir     session folder to create (copy it to <public_datasets>/<name>/)
suppressMessages({ library(Matrix); library(SeuratObject) })
a <- commandArgs(TRUE); obj_file <- a[1]; geo <- a[2]; out <- a[3]
t0 <- Sys.time(); say <- function(...) message(sprintf("[%4.0fs] ", as.numeric(difftime(Sys.time(), t0, units = "secs"))), ...)

o <- suppressWarnings(readRDS(obj_file)); md0 <- o@meta.data
bc_obj <- rownames(md0)                                   # e.g. AAACCCAAGTGGAAGA-1_mct1
sfx <- sub(".*_", "", bc_obj); core <- sub("_[^_]*$", "", bc_obj)
# object sample suffix -> GEO sample number (checked: every object barcode is in that GEO sample)
map <- c(s1 = 1, s2 = 2, s3 = 3, s4 = 4, s5 = 5, s6 = 6, s7 = 7, s8 = 8, s9 = 9, nt1 = 10, mct1 = 11, mct3 = 12)
stopifnot(all(sfx %in% names(map)))

# ---- raw counts from GEO, for the object's cells, genes = union of feature symbols -----------------
parts <- list(); gsm <- character(length(bc_obj))
for (s in names(map)) {
  f <- function(t) Sys.glob(file.path(geo, sprintf("GSM*_Sample_%d_%s", map[[s]], t)))
  bcs <- readLines(gzfile(f("barcodes.tsv.gz"))); ft <- read.delim(gzfile(f("features.tsv.gz")), header = FALSE)
  m <- as(readMM(gzfile(f("matrix.mtx.gz"))), "CsparseMatrix")
  dimnames(m) <- list(make.unique(ft$V2), bcs)
  want <- core[sfx == s]; stopifnot(all(want %in% bcs))
  m <- m[, want, drop = FALSE]; colnames(m) <- bc_obj[sfx == s]
  gsm[sfx == s] <- sub("_.*", "", basename(f("matrix.mtx.gz")))
  parts[[s]] <- m; say(s, ": ", ncol(m), " of ", length(bcs), " GEO barcodes kept, ", nrow(m), " features")
}
genes <- Reduce(union, lapply(parts, rownames))
counts <- do.call(cbind, lapply(parts, function(m) {
  tm <- as(m, "TsparseMatrix")
  sparseMatrix(i = match(rownames(m), genes)[tm@i + 1], j = tm@j + 1, x = tm@x,
               dims = c(length(genes), ncol(m)), dimnames = list(genes, colnames(m)))
}))
rm(parts); gc()
counts <- counts[, bc_obj]                                # object order (all tables below use it)
stopifnot(all(counts@x == round(counts@x)), all(counts@x >= 0))
say("raw counts: ", nrow(counts), " genes x ", ncol(counts), " cells, ", length(counts@x), " non-zero")

# ---- metadata (scStudio layout) --------------------------------------------------------------------
set.seed(20261224)
key <- format(Sys.time(), "%Y%m%d%H%M%S")
rnd <- character(0); while (length(unique(rnd)) < ncol(counts)) rnd <- unique(c(rnd, replicate(ncol(counts), paste(sample(c(letters, 0:9), 6, TRUE), collapse = ""))))
ids <- paste0(key, rnd[seq_len(ncol(counts))])
md <- data.frame(orig.ident = md0$sample,
                 sample = md0$sample, geo_sample = gsm, condition = md0$condition, sorting = md0$sorting,
                 published_clusters = as.character(md0$seurat_clusters),
                 barcodes = bc_obj, dataset = bc_obj, cell_id = ids,
                 library_size = colSums(counts), n_genes = colSums(counts > 0),
                 row.names = bc_obj, stringsAsFactors = FALSE)
colnames(counts) <- ids

# ---- clusters, reductions, report ------------------------------------------------------------------
res <- grep("^RNA_snn_res\\.", colnames(md0), value = TRUE)
cl <- md0[, res]; colnames(cl) <- sub("RNA_snn_res\\.", "res_", res); rownames(cl) <- ids
cl[] <- lapply(cl, function(x) factor(as.character(x), levels = levels(x)))
pca <- o@reductions$pca
x <- pca@cell.embeddings[bc_obj, ]; colnames(x) <- paste0("PC", seq_len(ncol(x))); rownames(x) <- ids
rot <- pca@feature.loadings; colnames(rot) <- paste0("PC", seq_len(ncol(rot)))
um <- as.data.frame(o@reductions$umap@cell.embeddings[bc_obj, ]); colnames(um) <- paste0("V", seq_len(ncol(um))); rownames(um) <- ids
ts <- as.data.frame(o@reductions$tsne@cell.embeddings[bc_obj, ]); colnames(ts) <- paste0("TSNE", seq_len(ncol(ts))); rownames(ts) <- ids
dimred <- list(pca = list(published_pca = list(sdev = pca@stdev, rotation = rot, x = as.data.frame(x))),
               umap = list(published_umap = um), tsne = list(published_tsne = ts))
cmd <- o@commands
report <- list(
  pca = list(published_pca = list(matrix = "published (Seurat ScaleData)", ncomponents = ncol(x),
                                  features = sprintf("%d variable genes (vst)", nrow(rot)), scaling = "TRUE")),
  umap = list(published_umap = list(method = "PCA", matrix = "published_pca", features = paste(cmd$RunUMAP.RNA.pca@params$dims, collapse = ","),
                                    min_dist = cmd$RunUMAP.RNA.pca@params$min.dist, nneigh = cmd$RunUMAP.RNA.pca@params$n.neighbors)),
  tsne = list(published_tsne = list(method = "PCA", matrix = "published_pca", features = paste(cmd$RunTSNE@params$dims, collapse = ","), perplexity = NA)),
  clustering = list(published_clusters = list(method = "PCA", matrix = "published_pca",
                                              features = paste(cmd$FindNeighbors.RNA.pca@params$dims, collapse = ","))))
clusters <- list(published_clusters = cl)

dir.create(out, recursive = TRUE, showWarnings = FALSE)
sv <- function(obj, f) { saveRDS(obj, file.path(out, paste0(f, ".rds"))); say("wrote ", f, ".rds (", round(file.size(file.path(out, paste0(f, ".rds"))) / 2^20, 1), " MiB)") }
sv(md, "metadata"); sv("rawCountMatrix", "mat_names"); sv(dimred, "dimred"); sv(clusters, "clusters")
sv(list(published_variable_genes = rownames(rot)), "hvgs"); sv(report, "report")
sv(list(), "dea"); sv(list(), "mkgs"); sv(rownames(counts), "genes")
sv(list(rawCountMatrix = counts), "countMatrices")
say("done")
