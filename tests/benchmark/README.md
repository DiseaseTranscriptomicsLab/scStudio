# scStudio runtime and memory benchmark

Measures how long each step of a standard scStudio workflow takes, and how much memory it
uses, at increasing numbers of cells. It was run on the public deployment
(https://compbio.imm.medicina.ulisboa.pt/app/scStudio) and on a laptop with Docker Desktop.

## Data

GSE279741 (Sousa et al. 2024, Cell Reports): 8 samples of mouse skeletal-muscle immune cells,
65,006 cells x 32,285 genes (Cell Ranger filtered matrices from GEO). `build_subsets.R` makes
nested random subsets of 1k, 2.5k, 5k, 10k, 15k, 20k, 25k, 30k, 40k, 45k and 50k cells, stratified
by sample, with a fixed seed (20261223), plus the full dataset. Each is saved as a Seurat
object of raw counts.

| Cells | Genes detected | Upload file |
|---|---|---|
| 1,000 | 19,290 | 3 MB |
| 2,500 | 21,229 | 6 MB |
| 5,000 | 22,638 | 29 MB |
| 10,000 | 23,878 | 57 MB |
| 15,000 | 24,640 | 38 MB (xz) |
| 20,000 | 25,164 | 50 MB (xz) |
| 25,000 | 25,581 | 63 MB |
| 30,000 | 3,000 variable genes | 7 MB (xz) |
| 45,000 | 3,000 variable genes | 10 MB (xz) |
| 65,006 (all) | 3,000 variable genes | 15 MB (xz) |

For 30k, 45k and the full dataset, `hvg_subset.R` keeps only 3,000 highly variable genes
before upload. They are chosen on all 65,006 cells with the rule the app uses (scran
modelGeneVar on log-normalized counts, ranked by biological variance, FDR <= 0.05), and the
same 3,000 genes are used at all three sizes.

## Workflow and parameters (scStudio defaults)

| Step | Module | Settings |
|---|---|---|
| upload, import, add samples | Data | Seurat .rds upload |
| gene filter (25k run only) | Quality control | keep genes detected in more than 5% of cells (1,250 cells): 8,851 genes kept |
| scran | Normalization | scran |
| hvg | Dimensionality reduction | scran modelGeneVar; top 1,000 genes with p <= 0.05 (can be fewer than 1,000) |
| pca | Dimensionality reduction | 100 PCs on the hvg subset, no scaling |
| umap | Dimensionality reduction | first 25 PCs |
| clustering | Clustering | Seurat graph-based, first 25 PCs, resolutions 0.1 to 2 |
| dea | DEA | MAST, aged vs young |
| sct | Normalization | SCTransform, run last so its extra matrix does not enlarge the other steps |

Cell QC filtering is not applied, so every run keeps all its cells.

## Results

Time / peak memory (GiB) of the container running each step. Server = public deployment;
Laptop = Docker Desktop with 6 GB of memory.

| Step | Server 5k | Server 10k | Server 15k | Server 20k | Server 25k (gene filter) | Laptop 1k | Laptop 2.5k | Laptop 5k |
|---|---|---|---|---|---|---|---|---|
| upload | 2 s / 0.7 | 2 s / 1.2 | 2 s / 1.2 | 3 s / 0.5 | 3 s / 0.7 | 1 s / 0.6 | 1 s / 0.9 | 1 s / 1.0 |
| import | 4 s / 1.0 | 8 s / 1.7 | 12 s / 2.2 | 16 s / 2.4 | 20 s / 3.0 | 2 s / 0.6 | 2 s / 0.9 | 4 s / 1.0 |
| add samples | 14 s / 1.0 | 24 s / 1.7 | 34 s / 2.2 | 46 s / 3.1 | 58 s / 3.1 | 2 s / 0.6 | 4 s / 0.9 | 10 s / 1.0 |
| gene filter | – | – | – | – | 56 s / 3.0 | – | – | – |
| scran | 1.6 min / 5.1 | 3.7 min / 9.2 | 7.2 min / 13.4 | 9.9 min / 18.5 | 10.9 min / 10.2 | 18 s / 1.6 | 44 s / 2.9 | 1.5 min / 5.2 |
| hvg | 64 s / 1.9 | 76 s / 3.0 | 85 s / 4.1 | 93 s / 5.4 | 28 s / 3.2 | 25 s / 1.7 | 27 s / 2.1 | 36 s / 3.3 |
| pca | 8 s / 2.8 | 34 s / 5.0 | 41 s / 7.2 | 43 s / 10.9 | 34 s / 5.6 | 11 s / 1.8 | 25 s / 2.1 | 26 s / 3.7 |
| umap | 25 s / 3.5 | 39 s / 5.5 | 37 s / 7.7 | 45 s / 9.8 | 47 s / 5.6 | 8 s / 2.0 | 11 s / 2.4 | 22 s / 3.7 |
| clustering | 28 s / 4.4 | 64 s / 8.2 | 1.9 min / 11.0 | 2.8 min / 15.5 | 3.5 min / 8.1 | 6 s / 1.6 | 12 s / 2.6 | 22 s / 4.4 |
| dea (MAST) | 15.5 min / 10.4 | 30.6 min / 20.5 | 44.4 min / 31.1 | 58.1 min / 42.2 | 23.3 min / 23.5 | 5.8 min / 3.3 | 13.3 min / 5.1 | needs > 6 GB |
| sct | 2.2 min / 7.5 | 3.4 min / 14.9 | 4.7 min / 22.8 | 5.9 min / 29.9 | 4.6 min / 15.7 | 32 s / 2.1 | 1.2 min / 4.5 | needs > 6 GB |

With 3,000 variable genes (server, no gene filter in the app):

| Step | Server 30k | Server 45k | Server 65k (all cells) |
|---|---|---|---|
| upload | 1 s / 0.7 | 1 s / 0.7 | 1 s / 0.5 |
| import | 14 s / 0.7 | 22 s / 0.8 | 38 s / 1.2 |
| add samples | 8 s / 0.8 | 10 s / 0.9 | 14 s / 1.2 |
| scran | 10.2 min / 5.5 | 19.5 min / 8.4 | 25.2 min / 12.5 |
| hvg | 16 s / 1.7 | 18 s / 2.0 | 20 s / 2.6 |
| pca | 25 s / 2.9 | 27 s / 4.1 | 48 s / 4.9 |
| umap | 54 s / 3.1 | 66 s / 4.1 | 88 s / 5.2 |
| clustering | 4.9 min / 4.0 | 10.7 min / 5.6 | 20.0 min / 6.9 |
| dea (MAST) | 12.8 min / 10.2 | 18.5 min / 14.4 | 25.7 min / 19.8 |
| sct | 1.9 min / 7.7 | 2.4 min / 11.1 | 3.1 min / 14.7 |
| full workflow | 31.7 min | 53.5 min | 77.5 min |

Exact values, including the number of memory readings behind each peak, are in
`results/step_memory_<run>.csv`.

### Practical guidance

- Memory grows roughly linearly with the number of cells. Differential expression with MAST
  is the most demanding step, at about 2.1 GiB per 1,000 cells.
- Filtering out rarely detected genes before normalization (QC module, Genes tab) reduces
  memory: at 25k cells, keeping genes detected in more than 5% of cells (8,851 genes) used
  less memory from normalization onwards than the unfiltered 20k run.
- Keeping only 3,000 highly variable genes runs the full dataset (65,006 cells) on the server
  in 78 minutes, with a highest step peak of 19.8 GiB (MAST at about 0.3 GiB per 1,000 cells).
- On a laptop, 6 GB of Docker memory runs the whole workflow at 2,500 cells. At 5,000 cells,
  MAST and SCTransform need more than 6 GB. Allow at least 12 GB for 5,000 cells and at least
  22 GB for 10,000 cells with all steps.
- The public server accepts uploads of at least 63 MB; a 114 MB file was rejected. Saving the
  Seurat object with `saveRDS(obj, file, compress = "xz")` makes it about half the size.

## Reproducibility

The 2,500-cell workflow was run twice from the same input file on the same laptop (Apple M1, local
Docker) and once on the public server (Intel Xeon). Sessions `4s2zwmd67r`, `8yjpydhe3e` (laptop) and
`2cibezzzqc` (server) were compared cell by cell, matching cells by barcode (`compare_sessions.R`;
results in `results/reproducibility_2.5k_local_r1_vs_r2.csv` and
`results/reproducibility_2.5k_local_vs_server.csv`).

| Result | Laptop run 1 vs run 2 | Laptop run 1 vs server |
|---|---|---|
| Raw, scran and SCTransform matrices | identical (largest difference 0) | identical (largest difference 7e-10, scran) |
| Highly variable genes | 666 of 666 shared | 666 of 666 shared |
| PCA, PCs 1-25 | identical | identical (correlation 1 for every PC) |
| Graph clustering, 20 resolutions (0.1-2) | identical (adjusted Rand index 1 at every resolution) | identical (adjusted Rand index 1 at every resolution) |
| MAST differential expression, 15,715 genes | identical; 5,303 genes at FDR < 0.05 in both | identical fold changes, adjusted p-values within 4e-11; same 5,303 genes at FDR < 0.05 |
| UMAP | different layout (mean overlap of 15 nearest neighbours 0.39) | different layout (0.38) |

UMAP and t-SNE ran without a fixed seed. They now use `set.seed(42)` (`dimred/tab_UMAP/server.R`,
`dimred/tab_TSNE/server.R`), and with that seed scater's UMAP and t-SNE give identical output on
repeated runs in the dimred image.

## How it is measured

- **Time:** `run_workflow.R` drives the app in headless Chrome and logs when each step starts
  (button click) and when its result appears (`results/steps.csv`).
- **Memory:** on the server, a logger records `docker stats` for every scStudio container about
  every 6 seconds (`SERVER_MEMORY_LOGGING.md`). On the laptop, `run_local.sh` runs one module
  container at a time and logs it the same way.
- `merge_memory.R` combines the two into one row per step (`results/step_memory_<run>.csv`).
  The columns are described at the top of that script.
- PCA, UMAP and DEA run as background jobs that the app checks for only every 30 s, so their
  times come from the container's CPU log (`cpu_seconds`), not the browser.
- Steps with fewer than about 10 memory readings (`samples`) are short compared with the
  sampling interval; their peak memory is a lower bound.

## Hardware and software

| | Server | Laptop |
|---|---|---|
| CPU | 2x Intel Xeon E5-2630 v4 (16 cores) | Apple M1 (8 cores) |
| Memory | 62 GB, no swap | 8 GB; Docker Desktop limited to 6 GB and 8 CPUs |
| Docker | 20.10.17, with ShinyProxy 2.6.1 | Docker Desktop 29.10.2; images (linux/amd64) run under Rosetta emulation |
| Limits | no per-container memory or CPU limits | one module container at a time |

Image versions are in `../../environment/scstudio_images.csv`.

## Files

| File | Contents |
|---|---|
| `build_subsets.R` | builds the input subsets from the GEO matrices |
| `hvg_subset.R` | keeps the top 3,000 variable genes before upload (30k, 45k and full-dataset runs) |
| `prefilter_genes.R` | applies the 5% gene filter before upload, for runs above 25k cells |
| `run_workflow.R` | runs the workflow in the browser (`--server=` for a local deployment, `--qc_min_cells=` for the gene filter); writes `results/steps.csv` and `results/workflow_tokens.csv` |
| `run_local.sh` | runs the workflow against local Docker containers and logs their memory |
| `merge_memory.R` | joins step times with the memory log |
| `download_session.R` | downloads a server session as `<token>.zip` through the interface, for comparison |
| `compare_sessions.R` | compares two sessions from the same input: matrices, HVGs, PCA, UMAP, clusters (adjusted Rand index), DE results |
| `SERVER_MEMORY_LOGGING.md` | commands run on the server (host details, memory logger, image versions) |
| `server_image_versions.csv` | R and key package versions in each image the server runs |
| `results/workflow_tokens.csv` | session token of every run; the server sessions are kept and can be opened with their token |
