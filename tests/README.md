# scStudio tests

Four test suites check scStudio's performance, data import and interoperability on the public
deployment (https://compbio.imm.medicina.ulisboa.pt/app/scStudio) and on local Docker. Each
folder has its own README with methods, full results and instructions to rerun.

Testing is ongoing: we keep adding datasets, sizes and checks, so this folder and the results
in it are updated as new tests are run. Earlier versions of the scripts and results remain
available in the repository history.

| Folder | What it tests | Result |
|---|---|---|
| [`benchmark/`](benchmark/) | Runtime and peak memory of each workflow step at 1,000 cells to the full 65,006-cell dataset | Full workflow at 20,000 cells: 81 min on the server, peak 42 GiB (MAST DEA); all 65,006 cells with 3,000 variable genes: 78 min, peak 19.8 GiB. See the table below |
| [`seurat_import/`](seurat_import/) | Import of Seurat v5 and v3/v4 objects | 4 of 4 configurations import with identical cells, genes, counts and metadata |
| [`geo_panel/`](geo_panel/) | Automatic import of public GEO series | 257 of 311 single-cell series (83%) load automatically |
| [`interop/`](interop/) | Conversion of an scStudio session to AnnData (`.h5ad`) | 13 of 13 checks pass; identifiers, metadata, matrices, embeddings and DE tables preserved |

## Runtime and memory at a glance

Public server (2x Xeon E5-2630 v4, 62 GB RAM), GSE279741 subsets, scStudio defaults. Time /
peak memory of the step's container in GiB.

| Step | 5,000 cells | 10,000 cells | 15,000 cells | 20,000 cells |
|---|---|---|---|---|
| Import (upload, import, add samples) | 20 s / 1.0 | 34 s / 1.7 | 48 s / 2.2 | 65 s / 3.1 |
| Normalization (scran) | 1.6 min / 5.1 | 3.7 min / 9.2 | 7.2 min / 13.4 | 9.9 min / 18.5 |
| Feature selection (top 1,000 genes) | 64 s / 1.9 | 76 s / 3.0 | 85 s / 4.1 | 93 s / 5.4 |
| PCA (100 PCs) | 8 s / 2.8 | 34 s / 5.0 | 41 s / 7.2 | 43 s / 10.9 |
| UMAP | 25 s / 3.5 | 39 s / 5.5 | 37 s / 7.7 | 45 s / 9.8 |
| Clustering (20 resolutions) | 28 s / 4.4 | 64 s / 8.2 | 1.9 min / 11.0 | 2.8 min / 15.5 |
| Differential expression (MAST) | 15.5 min / 10.4 | 30.6 min / 20.5 | 44.4 min / 31.1 | 58.1 min / 42.2 |
| Normalization (SCTransform) | 2.2 min / 7.5 | 3.4 min / 14.9 | 4.7 min / 22.8 | 5.9 min / 29.9 |
| **Whole workflow** | **21.7 min** | **41.8 min** | **61.7 min** | **80.9 min** |

On a laptop with 6 GB of Docker memory, the whole workflow runs at 2,500 cells in 16.6 min;
results at 1,000 to 5,000 cells, with gene filtering at 25,000 cells, and with 3,000 variable genes at
30,000 cells to the full dataset are in
[`benchmark/`](benchmark/).

## Environment

The versions of every module image (tag, digest, R and key packages) are in
[`../environment/scstudio_images.csv`](../environment/scstudio_images.csv), with the full
`sessionInfo()` and package list of each image in
[`../environment/scstudio_image_versions.txt`](../environment/scstudio_image_versions.txt).

## Requirements

- Browser-driven tests (`benchmark`, `seurat_import`, `geo_panel`): R with `chromote` and a
  local Google Chrome or Chromium.
- AnnData conversion (`interop`): R >= 4.3 with `anndataR`; Python environment in
  `interop/environment.yml` for the checks.
