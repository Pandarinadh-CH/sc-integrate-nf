#!/usr/bin/env python3
"""Rank marker genes for every cluster (Wilcoxon test) and plot the top hits."""
import argparse
import os

# Containers are read-only, so give numba and matplotlib a writable cache inside the task folder.
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(os.getcwd(), "tmp", "numba"))
os.environ.setdefault("MPLCONFIGDIR", os.path.join(os.getcwd(), "tmp", "matplotlib"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="integrated.h5ad")
    parser.add_argument("--groupby", default="leiden", help="obs column holding cluster labels")
    parser.add_argument("--n-genes", type=int, default=5, help="top markers per cluster to keep and plot")
    parser.add_argument("--threads", type=int, default=1)
    return parser.parse_args()


def main():
    args = parse_args()
    sc.settings.n_jobs = args.threads

    adata = sc.read_h5ad(args.input)
    sc.tl.rank_genes_groups(adata, groupby=args.groupby, method="wilcoxon")

    markers = sc.get.rank_genes_groups_df(adata, group=None)
    markers.to_csv("markers_all.csv", index=False)
    markers.groupby("group", observed=True).head(args.n_genes).to_csv("markers_top.csv", index=False)

    sc.pl.rank_genes_groups_dotplot(adata, n_genes=args.n_genes, show=False)
    plt.savefig("markers_dotplot.png", dpi=150, bbox_inches="tight")
    plt.close("all")
    print(f"Ranked markers for {markers['group'].nunique()} clusters")


if __name__ == "__main__":
    main()
