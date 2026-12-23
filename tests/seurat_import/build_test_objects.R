# Build the Seurat test objects used to check scStudio's Seurat import (select-data, load_srt).
#
# scStudio expects raw counts: every test object has raw counts in its active assay.
#
# Each object is built from simulated counts with a fixed seed, so the true raw counts and
# metadata are known exactly. They are saved in truth/ and compared with what scStudio imports
# (verify_import.R).
#
# Usage (from this folder):  Rscript build_test_objects.R
# Output: inputs/<case>.rds   files to upload to scStudio
#         truth/<case>.rds    list(counts = dgCMatrix genes x barcodes, metadata = data.frame,
#                                  expect = "import")
#         manifest.csv        case, description, expected outcome, size, md5, package versions

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
})

set.seed(20261223)
dir.create("inputs", showWarnings = FALSE)
dir.create("truth", showWarnings = FALSE)

# Simulated counts: 1,200 genes x 1,000 cells in two samples ---------------------------------
n_genes <- 1200
n_cells_per_sample <- 500

# Gene names: mostly symbol-like, plus some with "." and "-", which scStudio's merge step rewrites
gene_names <- c(sprintf("GENE%04d", 1:1150),
                sprintf("RP11-%dP13.%d", 1:25, 1:25),   # contains both "-" and "."
                sprintf("AC0%d.1", 1:25))               # contains "."
stopifnot(length(gene_names) == n_genes, !anyDuplicated(gene_names))

simulate_sample <- function(prefix, n_cells, shift) {
  gene_mean <- rgamma(n_genes, shape = 0.6, rate = 0.4)
  # two cell groups per sample, so PCA/UMAP/clustering have structure to find
  group <- sample(c("g1", "g2"), n_cells, replace = TRUE)
  de_genes <- 1:60 + shift
  mu <- outer(gene_mean, rep(1, n_cells))
  mu[de_genes, group == "g2"] <- mu[de_genes, group == "g2"] * 6
  lib_factor <- rlnorm(n_cells, 0, 0.35)
  mu <- sweep(mu, 2, lib_factor, `*`)
  m <- matrix(rnbinom(length(mu), mu = mu, size = 2), nrow = n_genes)
  barcodes <- paste0(prefix, "_",
                     stringi::stri_rand_strings(n_cells, 16, pattern = "[ACGT]"), "-1")
  dimnames(m) <- list(gene_names, barcodes)
  meta <- data.frame(sample = prefix,
                     condition = ifelse(prefix == "A", "control", "treated"),
                     true_group = group,
                     qc_score = round(runif(n_cells), 4),
                     row.names = barcodes)
  list(counts = as(m, "CsparseMatrix"), meta = meta)
}

A <- simulate_sample("A", n_cells_per_sample, shift = 0)
B <- simulate_sample("B", n_cells_per_sample, shift = 300)
counts_all <- cbind(A$counts, B$counts)
meta_all <- rbind(A$meta, B$meta)

standard_processing <- function(obj) {
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 500, verbose = FALSE)
  obj <- ScaleData(obj, verbose = FALSE)
  obj <- RunPCA(obj, npcs = 20, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:10, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
  obj <- RunUMAP(obj, dims = 1:10, verbose = FALSE)
  obj
}

cases <- list()
save_case <- function(name, obj, truth_counts, truth_meta, expect, description) {
  saveRDS(obj, file.path("inputs", paste0(name, ".rds")))
  saveRDS(list(counts = truth_counts, metadata = truth_meta, expect = expect),
          file.path("truth", paste0(name, ".rds")))
  cases[[name]] <<- data.frame(case = name, description = description, expected = expect)
  message("built ", name)
}

options(Seurat.object.assay.version = "v5")

# 1. Seurat v5, one counts layer, fully processed -------------------------------------------
obj1 <- CreateSeuratObject(counts_all, meta.data = meta_all, project = "test")
obj1 <- standard_processing(obj1)
save_case("01_v5_single_layer", obj1, counts_all, obj1[[]], "import",
          "Seurat v5 (Assay5), one counts layer; normalized, scaled, PCA, UMAP, clusters")

# 2. Seurat v5, layers split by sample (not joined) ------------------------------------------
obj2 <- CreateSeuratObject(counts_all, meta.data = meta_all, project = "test")
obj2[["RNA"]] <- split(obj2[["RNA"]], f = obj2$sample)
obj2 <- standard_processing(obj2)
stopifnot(all(c("counts.A", "counts.B") %in% Layers(obj2[["RNA"]])))
save_case("02_v5_split_layers", obj2, counts_all, obj2[[]], "import",
          "Seurat v5, counts split into one layer per sample (counts.A, counts.B), not joined")

# 3. Seurat v5, merge of two objects with different gene sets -------------------------------
genes_A <- gene_names[1:1100]
genes_B <- gene_names[101:1200]
objA <- CreateSeuratObject(A$counts[genes_A, ], meta.data = A$meta, project = "A")
objB <- CreateSeuratObject(B$counts[genes_B, ], meta.data = B$meta, project = "B")
obj3 <- merge(objA, objB)
# truth: union of genes, genes absent from a sample are 0 for its cells
truth3 <- counts_all
truth3[setdiff(gene_names, genes_A), colnames(A$counts)] <- 0
truth3[setdiff(gene_names, genes_B), colnames(B$counts)] <- 0
truth3 <- drop0(truth3)
save_case("03_v5_merged_different_genes", obj3, truth3, obj3[[]], "import",
          "Seurat v5 merge of two objects with partly different genes (split layers, unequal features)")

# 4. Seurat object with a v3/v4-style Assay ------------------------------------------------
options(Seurat.object.assay.version = "v3")
obj4 <- CreateSeuratObject(counts_all, meta.data = meta_all, project = "test")
obj4 <- standard_processing(obj4)
options(Seurat.object.assay.version = "v5")
stopifnot(class(obj4[["RNA"]])[1] == "Assay")
save_case("04_assay_v3_structure", obj4, counts_all, obj4[[]], "import",
          "Seurat object with a v3/v4-style Assay (built with SeuratObject 5, Assay.version v3)")

# Manifest -------------------------------------------------------------------------------------
manifest <- do.call(rbind, cases)
manifest$file <- file.path("inputs", paste0(manifest$case, ".rds"))
manifest$size_MB <- round(file.size(manifest$file) / 1e6, 2)
manifest$md5 <- unname(tools::md5sum(manifest$file))
manifest$n_genes <- n_genes
manifest$n_cells <- ncol(counts_all)
manifest$built_with <- sprintf("R %s; Seurat %s; SeuratObject %s",
                               getRversion(), packageVersion("Seurat"),
                               packageVersion("SeuratObject"))
write.csv(manifest, "manifest.csv", row.names = FALSE)
print(manifest[, c("case", "expected", "size_MB", "md5")])
