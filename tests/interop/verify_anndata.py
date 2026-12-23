"""Check an .h5ad made by session_to_anndata.R against reference values read straight from the
scStudio session (session_truth.R), then use it in scanpy.

Usage: python verify_anndata.py <file.h5ad> <truth dir> [report.csv]
Prints one line per check (PASS/FAIL) and exits non-zero if any check fails.
"""
import sys, glob, os
import numpy as np, pandas as pd, anndata as ad, scanpy as sc

h5ad, truth = sys.argv[1], sys.argv[2]
report = sys.argv[3] if len(sys.argv) > 3 else None
a = ad.read_h5ad(h5ad)
cells = pd.read_csv(os.path.join(truth, "cells.csv"), dtype={"barcode": str})
genes = pd.read_csv(os.path.join(truth, "genes.csv"), dtype={"gene": str})
summary = pd.read_csv(os.path.join(truth, "summary.csv"))
rows = []

def check(name, ok, detail=""):
    rows.append({"check": name, "result": "PASS" if ok else "FAIL", "detail": detail})
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")

def close(x, y):
    return np.allclose(np.asarray(x, float), np.asarray(y, float), rtol=1e-6, atol=1e-6, equal_nan=True)

check("dimensions", a.shape == (len(cells), len(genes)), f"{a.n_obs} cells x {a.n_vars} genes")
check("cell identifiers (barcodes)", list(a.obs_names) == list(cells.barcode))
check("scStudio cell_id", list(a.obs["cell_id"]) == list(cells.cell_id))
check("gene identifiers", list(a.var_names) == list(genes.gene))

meta_cols = [c for c in cells.columns if c != "barcode" and not c.startswith(("sum_", "nnz_"))
             and c in a.obs.columns]
bad = [c for c in meta_cols if not (a.obs[c].astype(str).values == cells[c].astype(str).values).all()
       and not (pd.api.types.is_numeric_dtype(cells[c]) and close(a.obs[c], cells[c]))]
check("metadata and clusters", not bad, f"{len(meta_cols)} columns" + (f"; differ: {bad}" if bad else ""))

for m in summary.matrices[0].split(";"):
    layer = "counts" if m == "rawCountMatrix" else m
    X = a.X if layer == a.uns["scStudio"]["X"] else a.layers[layer]
    layer = "X" if layer == a.uns["scStudio"]["X"] else f"layers['{layer}']"
    col = np.asarray(X.sum(axis=1)).ravel()
    gsum = np.asarray(X.sum(axis=0)).ravel()
    covered = genes[f"sum_{m}"].notna().values
    ok = close(col, cells[f"sum_{m}"]) and close(gsum[covered], genes.loc[covered, f"sum_{m}"])
    nnz = np.asarray((X != 0).sum(axis=1)).ravel()
    ok = ok and (nnz == cells[f"nnz_{m}"].values).all()
    check(f"matrix {m} ({layer})", ok, f"{covered.sum()} genes covered; per-cell and per-gene sums, non-zeros")

for f in sorted(glob.glob(os.path.join(truth, "emb_*.csv"))):
    eid = os.path.basename(f)[4:-4]
    e = pd.read_csv(f, index_col=0)
    key = f"X_{eid}"
    ok = key in a.obsm and list(e.index) == list(a.obs_names) and close(a.obsm[key], e.values)
    check(f"embedding {key}", ok, f"{e.shape[1]} components")

for c in [c for c in genes.columns if c.startswith("hvg_")]:
    check(f"variable genes {c}", (a.var[c].values == genes[c].values).all(), f"{int(genes[c].sum())} genes")

for f in sorted(glob.glob(os.path.join(truth, "dea_*.csv"))):
    did = os.path.basename(f)[:-4]
    d = pd.read_csv(f)
    u = a.uns.get(did)
    ok = u is not None and len(u) == len(d) and list(u.iloc[:, 0]) == list(d.iloc[:, 0])
    check(f"differential expression {did}", ok, f"{len(d)} genes")

# use it: neighbours, clustering and UMAP on the stored PCA, as a scanpy user would
pca_keys = [k for k in a.obsm if k.startswith("X_pca")]
try:
    sc.pp.neighbors(a, use_rep=pca_keys[0], n_pcs=25)
    sc.tl.leiden(a, flavor="igraph", n_iterations=2, key_added="leiden_scanpy")
    sc.tl.umap(a)
    check("scanpy: neighbors, leiden, umap on the stored PCA", True,
          f"{a.obs['leiden_scanpy'].nunique()} leiden clusters")
except Exception as e:
    check("scanpy: neighbors, leiden, umap on the stored PCA", False, repr(e))

if report:
    pd.DataFrame(rows).to_csv(report, index=False)
failed = sum(r["result"] == "FAIL" for r in rows)
print(f"{len(rows) - failed}/{len(rows)} checks passed")
sys.exit(1 if failed else 0)
