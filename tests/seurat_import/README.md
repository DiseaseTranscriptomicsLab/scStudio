# Seurat object import tests

Checks that scStudio's data module imports Seurat objects without changing their counts or
cell metadata, for the object layouts produced by Seurat v5 and by earlier versions.

## Result

All four configurations import correctly on the public deployment
(https://compbio.imm.medicina.ulisboa.pt/app/scStudio, data module image
`martabica/scstudio-selectdata`, see `../../environment/scstudio_images.csv`).

| Case | Object | Result | Session token |
|---|---|---|---|
| `01_v5_single_layer` | Seurat v5 (`Assay5`), one counts layer; normalized, scaled, PCA, UMAP and clusters | pass | 3yyasp41u1 |
| `02_v5_split_layers` | Seurat v5, counts split into one layer per sample (`counts.A`, `counts.B`), not joined | pass | em4grd213t |
| `03_v5_merged_different_genes` | Seurat v5 merge of two objects with partly different genes (split layers, unequal features) | pass | phbws5ps4z |
| `04_assay_v3_structure` | v3/v4-style `Assay`, built with SeuratObject 5 | pass | mjsbzyy7o2 |

Each object has 1,200 genes x 1,000 cells of simulated raw counts with a fixed seed, built with
R 4.5.2, Seurat 5.4.0 and SeuratObject 5.3.0 (`manifest.csv` has sizes and md5 checksums).
The sessions are kept on the server; open one in any module with Upload Session and its token.

## What is supported

scStudio imports the raw counts of the active assay and the full cell metadata (`meta.data`):

- Seurat v5 objects (`Assay5`) with a `counts` layer, or with split `counts.*` layers. Split
  layers are joined; genes absent from a layer are filled with zeros.
- Seurat v3/v4 objects (`Assay`) with a `counts` slot.
- Normalized and scaled data, reductions, graphs and other assays are not imported; scStudio
  recomputes them from the counts.
- Objects without raw counts (only `data` or `scale.data`) are not supported: every scStudio
  workflow starts from raw counts.

The data module reads `Assay5` layers with its own functions (`read_assay5_counts` in
`select-data/tab_SELECTDATA/server.R`), so it does not need Seurat v5 installed.

## What is checked

For each case, against the known input (`truth/<case>.rds`):

- every original cell barcode is present exactly once;
- the gene set is the same (after scStudio's rename of `.` to `-` in gene names);
- every count value is identical, matched by gene and barcode;
- every metadata column is present with identical values per cell.

The checks run twice on the deployment: on the session downloaded after the browser upload, and
on the session retrieved later by its token from a fresh browser (`results/zip_results.csv`,
`results/retrieved_results.csv`). `verify_import.R local` runs the import code in a local R
instead; it needs the package versions of the data module image (SeuratObject 4), because
SeuratObject 5 removed the `slot` argument used for v3/v4 assays.

## How to run

```bash
Rscript build_test_objects.R                     # inputs/, truth/, manifest.csv
Rscript run_browser_upload.R                     # upload through headless Chrome; keeps sessions
Rscript verify_import.R zip <case> results/browser/<case>.zip
Rscript retrieve_sessions.R                      # reopen every kept session by token and check it again
```

`run_browser_upload.R` takes a deployment URL as its first argument (for example
`http://localhost:3838` for local Docker) and `--delete` to remove the test sessions afterwards.
It needs R with `chromote` and a local Chrome.

## Files

| File | Contents |
|---|---|
| `build_test_objects.R` | builds the four test objects and their known contents |
| `run_browser_upload.R` | uploads each object through the web interface, saves and downloads the session |
| `retrieve_sessions.R` | reopens kept sessions by token in a fresh browser and downloads them |
| `verify_import.R` | compares an imported session with the known contents |
| `manifest.csv` | cases, expected outcome, file sizes, checksums, package versions |
| `session_tokens.csv` | token of each kept session and its last check |
| `results/` | check results, browser log and screenshots |
