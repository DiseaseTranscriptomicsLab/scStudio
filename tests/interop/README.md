# scStudio sessions: structure and conversion to AnnData

## What a session export contains

"Download" in any module saves the session as `<token>.zip`: the session's token folder,
one `.rds` file per kind of result. A module only writes the files for the steps that were run.

| File | R object | Contents |
|---|---|---|
| `metadata.rds` | data.frame, one row per cell | Cell metadata. Row names = original cell barcodes; `cell_id` = scStudio's internal cell id; columns from the uploaded object, QC metrics and per-matrix library sizes |
| `countMatrices.rds` | named list of matrices, genes x cells | `rawCountMatrix` (sparse `dgCMatrix`, raw counts) and one dense matrix per normalization, named by the user (e.g. `scran`, `sct`). Column names = `cell_id`, row names = gene names. A normalization can keep fewer genes (SCTransform drops genes) |
| `mat_names.rds` | character | Names of the matrices in `countMatrices.rds` |
| `genes.rds` | character | Gene names of the raw count matrix (written when the session is downloaded) |
| `hvgs.rds` | named list of character vectors | Variable-gene subsets, by identifier |
| `dimred.rds` | list: `pca`, `umap` | `pca$<id>` = `prcomp`-like list (`x` scores, cells x PCs; `rotation` loadings, genes x PCs; `sdev`); `umap$<id>` = data.frame, cells x components. Row names = `cell_id` |
| `clusters.rds` | named list of data.frames | One per clustering analysis; rows = `cell_id`, one factor column per resolution (`res_0.1` ... `res_2`) |
| `dea.rds` | named list of data.frames | One table per differential expression analysis, named `<id>_<method>`: gene, adjusted p-value, % expressing cells per group, log2 fold changes (mean, median), SNR, Cohen's d, score |
| `mkgs.rds` | named list | Marker-gene results (Clustering module) |
| `report.rds` | nested list | Settings of every step (methods, matrices, parameters, groups compared), used for the report and kept in the AnnData `uns` |
| `gene_qc.rds`, `doublets.rds`, `colours.rds` | lists | QC metrics, doublet scores and colour choices, when those modules were used |

All objects describing cells use the same cell order. Matrices, embeddings and clusters are keyed
by `cell_id`; `metadata$cell_id` links them to the original barcodes (row names of the metadata).

## Converting a session to AnnData (.h5ad)

```bash
Rscript session_to_anndata.R <token folder or token.zip> session.h5ad
```

Needs R >= 4.3 with the Bioconductor package `anndataR` (`BiocManager::install("anndataR")`).
The header of `session_to_anndata.R` gives the full layout. In short:

| AnnData | From the session |
|---|---|
| `obs_names` | original cell barcodes (`obs$cell_id` keeps scStudio's id) |
| `var_names` | gene names |
| `X` | first normalized matrix (e.g. scran); raw counts if there is none |
| `layers['counts']` | raw counts |
| `layers['<name>']` | other normalized matrices (e.g. `sct`); `var['in_<name>']` marks the genes each covers |
| `obs` | all metadata, plus clusters as `<analysis>_res_<resolution>` |
| `var` | `hvg_<set>` flags and the feature-selection statistics |
| `obsm['X_<id>']` | PCA scores and UMAP coordinates |
| `varm['PCs_<id>']` | PCA loadings |
| `uns['dea_<id>']` | differential expression tables |
| `uns['scStudio']` | token, matrix names, PCA variance, analysis settings |

## Checking a conversion

```bash
Rscript session_truth.R <token folder> truth/          # reference values read from the session
conda env create -f environment.yml && conda activate scstudio-anndata
python verify_anndata.py session.h5ad truth/ checks.csv
```

`verify_anndata.py` compares identifiers, metadata, clusters, every matrix (per-cell and per-gene
sums, non-zero counts), embeddings, variable genes and DE tables with the reference values, then
runs scanpy neighbours, Leiden clustering and UMAP on the stored PCA.
