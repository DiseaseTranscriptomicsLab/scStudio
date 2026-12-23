# Convert an scStudio session (the token folder, or the <token>.zip from "Download") to an AnnData
# .h5ad file, keeping cell and gene identifiers, metadata, every expression matrix, embeddings,
# clusters, variable-gene sets, differential expression tables and the analysis settings.
#
# Usage: Rscript session_to_anndata.R <token folder or token.zip> [out.h5ad]
# Needs: R >= 4.3, Bioconductor package anndataR (>= 1.0), Matrix.
#
# Layout of the .h5ad (cells x genes, as AnnData expects):
#   obs_names        original cell barcodes (rownames of metadata.rds); obs$cell_id = scStudio's
#                    internal cell id, used as column name in the session's matrices and embeddings
#   var_names        gene names as stored in the session (rownames of the raw count matrix)
#   X                the first normalized matrix of the session (e.g. scran; uns$scStudio$X names it);
#                    raw counts when the session has no normalized matrix
#   layers$counts    raw counts (sparse)
#   layers$<name>    every other normalized matrix (e.g. sct), stored sparse. A matrix
#                    computed on fewer genes (SCTransform drops genes) has 0 for the genes it lacks;
#                    var$in_<name> marks which genes it covers.
#   obs              all cell metadata, plus clusters as <analysis>_res_<resolution> (categorical)
#   var              hvg_<set> (TRUE for genes in each variable-gene subset) and the gene-variance
#                    table of the feature selection (hvgstat_<set>_<column>)
#   obsm$X_<id>      each PCA (scores) and UMAP of the session, named by its identifier
#   varm$PCs_<id>    PCA loadings (0 for genes not used in that PCA)
#   uns$scStudio     session token, matrix names, PCA variance, analysis settings (report.rds)
#   uns$dea_<id>     differential expression results, one table per analysis (dea_ prefix added if missing)

suppressPackageStartupMessages({ library(Matrix); library(anndataR) })

args <- commandArgs(trailingOnly = TRUE)
src <- normalizePath(args[1])
if (grepl("\\.zip$", src)) {
  tmp <- tempfile("scstudio_session_"); unzip(src, exdir = tmp)
  src <- dirname(list.files(tmp, "^metadata\\.rds$", recursive = TRUE, full.names = TRUE)[1])
}
token <- basename(src)
out <- if (length(args) > 1) args[2] else paste0(token, ".h5ad")
rd <- function(name) { f <- file.path(src, paste0(name, ".rds")); if (file.exists(f)) readRDS(f) else NULL }

meta <- rd("metadata"); mats <- rd("countMatrices"); dimred <- rd("dimred")
clusters <- rd("clusters"); hvgs <- rd("hvgs"); dea <- rd("dea"); report <- rd("report")
stopifnot(!is.null(meta), !is.null(mats), "rawCountMatrix" %in% names(mats))

# ---- cells: matrices and embeddings use scStudio's cell_id; metadata rows are the original barcodes
raw <- as(mats$rawCountMatrix, "CsparseMatrix")
cell_id <- colnames(raw)
stopifnot(identical(meta$cell_id, cell_id))           # same cells, same order
barcode <- rownames(meta)
stopifnot(!anyDuplicated(barcode))
genes <- rownames(raw)
by_cell <- function(x, what) {                        # rows of x (keyed by cell_id) in session order
  stopifnot(all(cell_id %in% rownames(x)))
  x <- as.matrix(x[cell_id, , drop = FALSE]); rownames(x) <- barcode; x
}

obs <- meta
for (a in names(clusters)) {
  cl <- clusters[[a]][cell_id, , drop = FALSE]
  for (r in colnames(cl)) obs[[paste0(a, "_", r)]] <- factor(cl[[r]])
}
rownames(obs) <- barcode

# ---- genes
var <- data.frame(row.names = genes)
for (s in names(hvgs)) var[[paste0("hvg_", s)]] <- genes %in% hvgs[[s]]
for (s in names(report$hvgs)) {
  tab <- report$hvgs[[s]]$table
  if (is.data.frame(tab)) for (cc in colnames(tab))
    if (is.numeric(tab[[cc]])) var[[paste0("hvgstat_", s, "_", make.names(cc))]] <- tab[genes, cc]
}

# ---- matrices (AnnData is cells x genes)
to_cells_x_genes <- function(m, n) {
  m <- as(as(m, "CsparseMatrix"), "generalMatrix")
  stopifnot(identical(colnames(m), cell_id))
  if (!identical(rownames(m), genes)) {               # fewer genes than the raw matrix: pad with 0
    var[[paste0("in_", n)]] <<- genes %in% rownames(m)
    full <- Matrix(0, length(genes), ncol(m), sparse = TRUE, dimnames = list(genes, cell_id))
    full[rownames(m), ] <- m; m <- full
  }
  m <- t(m); dimnames(m) <- list(barcode, genes); m
}
layers <- list(counts = to_cells_x_genes(raw, "counts"))
for (n in setdiff(names(mats), "rawCountMatrix")) layers[[n]] <- to_cells_x_genes(mats[[n]], n)

# ---- embeddings and loadings
obsm <- list(); varm <- list(); pca_var <- list()
for (id in names(dimred$pca)) {
  p <- dimred$pca[[id]]
  obsm[[paste0("X_", id)]] <- by_cell(p$x)
  L <- matrix(0, length(genes), ncol(p$rotation), dimnames = list(genes, colnames(p$rotation)))
  L[rownames(p$rotation), ] <- p$rotation
  varm[[paste0("PCs_", id)]] <- L
  pca_var[[id]] <- p$sdev^2
}
for (id in names(dimred$umap)) obsm[[paste0("X_", id)]] <- by_cell(dimred$umap[[id]])

# ---- unstructured: settings and DE tables (index vectors of cell groups kept as given)
scalarize <- function(x) {                            # keep what HDF5 can store: vectors, data frames
  if (is.data.frame(x)) return(NULL)                  # large tables are already in var or uns$dea_*
  if (is.list(x)) { y <- lapply(x, scalarize); y[!vapply(y, is.null, TRUE)] }
  else if (is.atomic(x)) x else NULL
}
uns <- list(scStudio = list(token = token, matrices = names(mats),
                            exported = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                            converter = paste("session_to_anndata.R; anndataR", packageVersion("anndataR")),
                            pca_variance = pca_var,
                            settings = scalarize(report)))
for (id in names(dea)) { d <- dea[[id]]; colnames(d) <- make.names(colnames(d)); rownames(d) <- NULL
                         uns[[if (startsWith(id, "dea_")) id else paste0("dea_", id)]] <- d }

# X = the first normalized matrix (the usual AnnData layout: normalized values in X, raw counts in
# layers$counts); with no normalized matrix in the session, X = raw counts
x_name <- if (length(layers) > 1) names(layers)[2] else "counts"
uns$scStudio$X <- x_name
adata <- AnnData(X = layers[[x_name]], obs = obs, var = var, layers = layers[names(layers) != x_name],
                 obsm = obsm, varm = varm, uns = uns)
write_h5ad(adata, out, mode = "w")
message(sprintf("wrote %s: %d cells x %d genes; layers: %s; obsm: %s; obs columns: %d; uns: %s",
                out, nrow(obs), nrow(var), paste(c(paste0("X=", x_name), setdiff(names(layers), x_name)), collapse = ", "),
                paste(names(obsm), collapse = ", "), ncol(obs), paste(names(uns), collapse = ", ")))
