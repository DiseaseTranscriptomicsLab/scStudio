# Public analysis: sustained macrophage study (GSE276345)

Builds an scStudio session for the tumour-infiltrating immune cell dataset from GEO
[GSE276345](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276345). The session can be
published under "Public analyses" in the Data module.

## Where each part comes from

| Session part | Source |
|---|---|
| Raw counts (`rawCountMatrix`) | GEO 10x files of the 12 samples (GSM8496811–GSM8496822). Only the 40,446 cells kept in the published analysis are included. |
| Cell annotation | The published Seurat object: `sample`, `condition` (NT, PT, MCT 12 h, MCT 72 h), `sorting`, and `published_clusters` (`seurat_clusters`). |
| Clusters (`published_clusters`) | The object's Louvain clusters at resolutions 0.1 to 2 (`RNA_snn_res.*`). |
| PCA, t-SNE, UMAP | The object's reductions: 100 PCs on 4,000 variable genes (vst), 3-D t-SNE, 10-D UMAP. |
| Also added | `geo_sample` (GSM accession), and `library_size` and `n_genes` computed from the raw counts. |

The object's `counts` slot holds non-integer values, some of them negative, so it is not used.
scStudio works from raw counts, and these are taken from GEO. Every barcode in the object was found
in its GEO sample.

| Object sample | GEO sample | Condition | Cells kept / GEO barcodes |
|---|---|---|---|
| S1-NT | Sample_1 | NT | 1,603 / 1,923 |
| S2-MCT | Sample_2 | MCT – 72h | 1,445 / 1,897 |
| S3-PT | Sample_3 | PT | 7,049 / 8,500 |
| S4-NT | Sample_4 | NT | 5,479 / 6,756 |
| S5-MCT | Sample_5 | MCT – 72h | 4,715 / 6,191 |
| S6-PT | Sample_6 | PT | 1,458 / 1,635 |
| S7-PT | Sample_7 | PT | 1,890 / 2,120 |
| S8-NT | Sample_8 | NT | 3,745 / 4,373 |
| S9-MCT | Sample_9 | MCT – 72h | 2,415 / 2,880 |
| NT1 | Sample_10 | NT | 3,207 / 3,855 |
| MCT1 | Sample_11 | MCT – 12h | 3,689 / 4,476 |
| MCT3 | Sample_12 | MCT – 12h | 3,751 / 4,328 |

Result: 40,446 cells × 33,502 genes, with 127 million non-zero counts. countMatrices.rds is 285 MB.
Genes are the union of the feature symbols: samples 10–12 have 32,285 features and the others 31,053.

## Checks

On a laptop with Docker limited to 6 GB, using the deployed module images:

- **Data module:** the session opens as a public analysis in 15 s, using 2.1 GiB of memory. It shows
  40,446 cells and all the metadata columns.
- **Dimensionality reduction module:** lists `published_umap` and `published_tsne`.
- **Clustering module:** plots the published clusters on the t-SNE and shows all 20 resolutions in
  the cluster tree.

Marker genes and differential expression need a normalized matrix. Run Normalization in the app
on the server before publishing.

## How to build

```bash
# 1. GEO files (about 530 MB)
for i in $(seq 11 22); do n=$((i-10)); for t in barcodes.tsv features.tsv matrix.mtx; do
  curl -sfO "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8496nnn/GSM84968${i}/suppl/GSM84968${i}_Sample_${n}_${t}.gz"
done; done

# 2. The Seurat object is 22.6 GB (26.5 GB uncompressed). If it does not fit in RAM, write a copy
#    without the expression matrices (about 40 MB); the build only needs meta.data and reductions.
python3 slim_rds.py srt-total-dataset.rds 2 srt_slim.rds

# 3. Build the session (about 2 min and 7 GB peak memory)
Rscript build_cs1_session.R srt_slim.rds <geo_dir> <out_dir>
```

To publish, copy `<out_dir>` to `<public_datasets>/<name>/`. Alternatively, open it in the app,
run Normalization, and use "Publish Analysis".

## Files

| File | Purpose |
|---|---|
| `build_cs1_session.R` | Builds the session folder from the object and the GEO files. |
| `slim_rds.py` | Streams an `.rds` without loading it. It prints the structure with byte sizes and writes a copy without the large vectors. It also samples the dropped vectors, which is how the non-integer `counts` slot was found. Needs only the Python standard library. |
