# GEO ingestion test panel

Tests scStudio's automatic GEO import on real submissions: each GEO series is loaded through
the data module exactly as a user would (GEO ID, then Load), on the public deployment.

## Result

257 of 311 single-cell GEO series (83%) loaded automatically (23-24 Dec 2026, data module image
`martabica/scstudio-selectdata:1.2`). Loaded series held a median of 14,789 cells (largest
230,285); the median load took 55 s and 90% finished within 170 s.

| Ingestion route | Series tested | Loaded | Loaded (%) | Import error | App crashed | Timed out |
|---|---|---|---|---|---|---|
| Workflow 1: tables (CSV, TSV, TXT, XLSX) | 116 | 95 | 82 | 13 | 7 | 1 |
| Workflow 2: 10x MEX files | 134 | 118 | 88 | 3 | 2 | 11 |
| Workflow 3: 10x HDF5 (.h5) | 39 | 32 | 82 | 2 | 1 | 4 |
| Nested archives (one .tar.gz per sample) | 16 | 12 | 75 | 4 | 0 | 0 |
| Formats outside the three workflows (h5ad, rds, zip) | 6 | 0 | 0 | 6 | 0 | 0 |
| **All** | **311** | **257** | **83** | **28** | **10** | **16** |

- **Metadata matching.** In all 254 loads where it could be checked, the cell metadata had
  exactly one row per loaded cell. In 212 of the 257 loaded series, GEO sample annotations
  (characteristics such as tissue, disease state or donor) were transferred to the cells of the
  matching sample.
- **App crashed** means the app process stopped during import; 7 of the 10 were large text
  tables, which are read into memory as dense matrices.
- **Timed out** means the load had not finished after 60 minutes.

Per-series results are in `results/geo_panel_by_workflow.csv`; `results/geo_pass_fail.csv`
lists only the accession and pass or fail.

## Panel

- Most series come from an NCBI E-utilities search of GEO (human and mouse series of type
  "expression profiling by high throughput sequencing" mentioning single-cell RNA-seq,
  published 2019-2025); some were chosen by hand.
- Only series whose supplementary files total at most 600 MB were tested.
- 12 retrieved series turned out to hold bulk or pseudobulk data, not single-cell counts. They
  are excluded from the results; `results/excluded_not_single_cell.csv` gives the reason for
  each.

## Import fixes made from the panel

The panel exposed import issues that were fixed in the data module before the final run:

- 10x `.h5` files could not be read: the `hdf5r` package was missing from the image.
- Excel (`.xlsx`) files were never recognized, and `readxl` was not installed.
- Tables with title rows above the header, or with repeated gene names, were rejected.
- MEX files with `.txt` or uncompressed extensions, or with the sample label after the file
  type (`barcodes_A.tsv.gz`), were not paired. Matrices stored as cells x genes are now
  transposed.
- Files whose names lack a GEO sample accession are now attributed to the series.
- When no count matrix is found, the import stops with a message saying so.

## When an import fails

The data module shows "Download failed." and the session is unchanged. The "Upload data" panel
of the same module accepts count tables, Seurat and SingleCellExperiment `.rds` files, 10x MEX
triplets and 10x `.h5` files, with an optional cell metadata table:

| What the GEO record holds | What to do |
|---|---|
| Seurat or SingleCellExperiment `.rds` objects with raw counts | Download the file and upload it as "Seurat (.rds)" or "SingleCellExperiment (.rds)". |
| AnnData `.h5ad` files | Convert to a SingleCellExperiment `.rds` (for example with zellkonverter) or to 10x `.h5`, then upload. |
| `.zip` archives, or several assays or modalities in one record | Download, unpack and upload only the gene expression count files. |
| Count tables in an unusual layout (legacy Excel, several header rows, genes in columns) | Save the table with genes in rows, cells in columns and gene names in the first column, then upload it as a table. |
| Processed values only (normalized, log-transformed or TPM) | Not supported: scStudio workflows start from raw counts. |
| Large datasets that time out or stop the app | Run scStudio locally with Docker and upload the files there. |

## How to run

```bash
Rscript run_geo_panel.R GSE138852 GSE125449 --timeout=3600       # load only; nothing is saved
Rscript run_geo_panel.R GSE138852 --server=http://localhost:3838/  # against a local deployment
Rscript summarise_panel.R                                          # writes results/geo_pass_fail.csv
```

`--build` also runs "Add samples", which builds and saves a session; `--keep` keeps those
sessions, and `--delete_tokens=a,b` deletes sessions by token. Needs R with `chromote` and a
local Chrome. Several copies can run in parallel against the same server.

## Files

| File | Contents |
|---|---|
| `run_geo_panel.R` | loads each GEO series in a headless browser and records the outcome |
| `summarise_panel.R` | one row per series (last attempt), without the excluded series |
| `results/geo_panel.csv` | every attempt: token, load time, outcome, datasets, cells, genes, metadata columns, messages. It includes attempts made before the import fixes, and loads stopped at the timeout that an earlier version of the script recorded as loaded; the summary files use the last attempt and count a load as passed only if its cells were listed |
| `results/geo_panel_by_workflow.csv` | last attempt per series with its ingestion route |
| `results/geo_pass_fail.csv` | accession and pass or fail |
| `results/excluded_not_single_cell.csv` | excluded series and why |
| `results/<GSE>_samples.csv`, `_metadata_columns.txt`, `_metadata_preview.csv` | what the module listed for each series |
| `results/screens/` | screenshot of the module after each load |
