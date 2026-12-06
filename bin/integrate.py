#!/usr/bin/env python3
"""Merge QC'd samples, normalize, correct batch effects with Harmony, then embed and cluster."""
import argparse
import os

# Containers are read-only, so give numba and matplotlib a writable cache inside the task folder.
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(os.getcwd(), "tmp", "numba"))
os.environ.setdefault("MPLCONFIGDIR", os.path.join(os.getcwd(), "tmp", "matplotlib"))

import anndata as ad
import harmonypy as hm
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs="+", required=True, help="per-sample .qc.h5ad files")
    parser.add_argument("--min-cells", type=int, default=3, help="drop genes detected in fewer cells")
    parser.add_argument("--n-hvg", type=int, default=2000, help="highly variable genes used for PCA")
    parser.add_argument("--n-pcs", type=int, default=30, help="principal components")
    parser.add_argument("--resolution", type=float, default=0.5, help="Leiden resolution")
    parser.add_argument("--threads", type=int, default=1)
    return parser.parse_args()


def harmony(adata, batch_key):
    """Run Harmony on the PCA embedding.

    harmonypy 0.x returns Z_corr as PCs x cells, harmonypy 2.x as cells x PCs.
    Check the shape instead of trusting either convention.
    """
    result = hm.run_harmony(adata.obsm["X_pca"], adata.obs, batch_key)
    corrected = np.asarray(result.Z_corr)
    if corrected.shape[0] != adata.n_obs:
        corrected = corrected.T
    adata.obsm["X_pca_harmony"] = corrected


def plot_umaps(adata):
    fig, axes = plt.subplots(1, 3, figsize=(18, 5), layout="constrained")
    sc.pl.embedding(adata, basis="umap_uncorrected", color="sample", ax=axes[0], show=False,
                    title="Before Harmony")
    sc.pl.umap(adata, color="sample", ax=axes[1], show=False, title="After Harmony")
    sc.pl.umap(adata, color="leiden", ax=axes[2], show=False, title="Leiden clusters",
               legend_loc="on data")
    fig.savefig("umap_integration.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    args = parse_args()
    sc.settings.n_jobs = args.threads

    samples = [sc.read_h5ad(path) for path in sorted(args.inputs)]
    pd.DataFrame([s.uns["qc_summary"] for s in samples]).to_csv("qc_summary.csv", index=False)

    adata = ad.concat(samples, join="inner", merge="same")
    adata.obs["sample"] = adata.obs["sample"].astype("category")
    sc.pp.filter_genes(adata, min_cells=args.min_cells)

    # Keep raw counts for later use (pseudobulk, DE); X becomes log-normalized expression
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_hvg, batch_key="sample")
    sc.pp.pca(adata, n_comps=args.n_pcs, mask_var="highly_variable")

    # Before integration: neighbors and UMAP on the uncorrected PCs
    sc.pp.neighbors(adata, use_rep="X_pca")
    sc.tl.umap(adata)
    adata.obsm["X_umap_uncorrected"] = adata.obsm["X_umap"].copy()

    # After integration: the same steps on Harmony-corrected PCs, then Leiden clusters
    harmony(adata, batch_key="sample")
    sc.pp.neighbors(adata, use_rep="X_pca_harmony")
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution, flavor="igraph", n_iterations=2, directed=False)

    plot_umaps(adata)
    adata.write_h5ad("integrated.h5ad", compression="gzip")
    print(f"{adata.n_obs} cells, {adata.n_vars} genes, {adata.obs['leiden'].nunique()} clusters")


if __name__ == "__main__":
    main()
