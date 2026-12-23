# scStudio runtime and memory benchmark

Measures how long each step of a standard scStudio workflow takes, and how much memory it
uses, at increasing numbers of cells, on the public deployment
(https://compbio.imm.medicina.ulisboa.pt/app/scStudio).

## Data

GSE279741 (Sousa et al. 2024, Cell Reports; case study 2): 8 samples of mouse skeletal-muscle
immune cells, 65,006 cells x 32,285 genes (Cell Ranger filtered matrices from GEO).
`build_subsets.R` makes nested random subsets of 5k, 10k, 20k and 40k cells, stratified by
sample, with a fixed seed, plus the full dataset, saved as Seurat objects of raw counts.
QC filtering is not applied.

## Workflow and parameters (scStudio defaults)

| Step | Module | Settings |
|---|---|---|
| upload, import, add samples | Data | Seurat .rds upload |
| scran | Normalization | scran |
| hvg | Dimensionality reduction | scran modelGeneVar; subset = top 1,000 genes with p <= 0.05 (can be fewer than 1,000) |
| pca | Dimensionality reduction | 100 PCs on the hvg subset, no scaling |
| umap | Dimensionality reduction | first 25 PCs |
| clustering | Clustering | Seurat graph-based, first 25 PCs, resolutions 0.1 to 2 |
| dea | DEA | MAST, aged vs young |
| sct | Normalization | SCTransform, run last so its extra matrix does not enlarge the other steps |

## How it is measured

- **Time:** `run_workflow.R` drives the app in headless Chrome and logs when each step starts
  (button click) and when its result appears (`results/steps.csv`).
- **Memory:** a logger on the server records `docker stats` for every scStudio container about
  every 6 seconds (`SERVER_MEMORY_LOGGING.md`).
- `merge_memory.R` combines the two into one row per step (`results/step_memory_<run>.csv`).
  The columns are described at the top of that script.
- PCA, UMAP and DEA run as background jobs that the app checks for only every 30 s, so their
  times come from the server's CPU log (`cpu_seconds`), not the browser.
- Steps with fewer than about 10 memory readings (`samples`) are short compared with the
  sampling interval; their peak memory is a lower bound.

## Files

| File | Contents |
|---|---|
| `build_subsets.R` | builds the input subsets from the GEO matrices |
| `run_workflow.R` | runs the workflow in the browser, writes `results/steps.csv`, `results/workflow_tokens.csv` |
| `merge_memory.R` | joins step times with the server memory log |
| `SERVER_MEMORY_LOGGING.md` | commands run on the server (host details, memory logger, image versions) |
| `server_image_versions.csv` | R and key package versions in each image the server runs |
| `results/workflow_tokens.csv` | session token of every run; sessions are kept on the server |

## Server

2x Intel Xeon E5-2630 v4 (16 cores), 62 GB RAM, no swap, Docker 20.10.17, ShinyProxy 2.6.1,
no per-container memory or CPU limits.
