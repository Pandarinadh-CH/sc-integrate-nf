#!/usr/bin/env python3
"""Per-sample QC: read a 10x .h5 matrix, compute QC metrics, plot them, filter low-quality cells."""
import argparse
import os

# Containers are read-only, so give numba and matplotlib a writable cache inside the task folder.
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(os.getcwd(), "tmp", "numba"))
os.environ.setdefault("MPLCONFIGDIR", os.path.join(os.getcwd(), "tmp", "matplotlib"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Cell Ranger filtered_feature_bc_matrix.h5")
    parser.add_argument("--sample", required=True, help="sample ID; also prefixes every cell barcode")
    parser.add_argument("--min-genes", type=int, default=200, help="drop cells with fewer genes")
    parser.add_argument("--max-genes", type=int, default=5000, help="drop cells with more genes")
    parser.add_argument("--max-pct-mt", type=float, default=20.0, help="drop cells above this %% mitochondrial")
    parser.add_argument("--threads", type=int, default=1)
    return parser.parse_args()


def plot_qc(adata, args):
    """One violin per QC metric, with the filtering cut-offs drawn as red dashed lines."""
    panels = [
        ("n_genes_by_counts", "Genes per cell", [args.min_genes, args.max_genes]),
        ("total_counts", "UMI counts per cell", []),
        ("pct_counts_mt", "% mitochondrial counts", [args.max_pct_mt]),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    for ax, (column, title, cutoffs) in zip(axes, panels):
        ax.violinplot(adata.obs[column].to_numpy(), showmedians=True)
        for cutoff in cutoffs:
            ax.axhline(cutoff, color="red", linestyle="--", linewidth=1)
        ax.set_title(title)
        ax.set_xticks([])
    fig.suptitle(f"{args.sample}: QC before filtering ({adata.n_obs} cells)")
    fig.tight_layout()
    fig.savefig(f"{args.sample}_qc.png", dpi=150)
    plt.close(fig)


def main():
    args = parse_args()
    sc.settings.n_jobs = args.threads

    adata = sc.read_10x_h5(args.input)
    adata.var_names_make_unique()
    adata.obs_names = [f"{args.sample}_{barcode}" for barcode in adata.obs_names]
    adata.obs["sample"] = args.sample

    # Per-cell QC metrics: genes detected, total counts, % of counts from mitochondrial genes
    adata.var["mt"] = np.asarray(adata.var_names.str.upper().str.startswith("MT-"), dtype=bool)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    plot_qc(adata, args)

    cells_before = adata.n_obs
    keep = (
        (adata.obs["n_genes_by_counts"] >= args.min_genes)
        & (adata.obs["n_genes_by_counts"] <= args.max_genes)
        & (adata.obs["pct_counts_mt"] <= args.max_pct_mt)
    ).to_numpy()
    adata = adata[keep].copy()

    # Stored inside the file so INTEGRATE can build one summary table for all samples
    adata.uns["qc_summary"] = {
        "sample": args.sample,
        "cells_before": int(cells_before),
        "cells_after": int(adata.n_obs),
        "min_genes": args.min_genes,
        "max_genes": args.max_genes,
        "max_pct_mt": args.max_pct_mt,
    }
    adata.write_h5ad(f"{args.sample}.qc.h5ad")
    print(f"{args.sample}: kept {adata.n_obs} of {cells_before} cells")


if __name__ == "__main__":
    main()
