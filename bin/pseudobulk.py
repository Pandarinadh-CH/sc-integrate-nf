#!/usr/bin/env python3
"""Pseudobulk: add up raw counts for every sample x cluster group, for DESeq2 or edgeR."""
import argparse
import os

# Containers are read-only, so give numba and matplotlib a writable cache inside the task folder.
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(os.getcwd(), "tmp", "numba"))
os.environ.setdefault("MPLCONFIGDIR", os.path.join(os.getcwd(), "tmp", "matplotlib"))

import pandas as pd
import scanpy as sc
from scipy import sparse


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="integrated.h5ad")
    return parser.parse_args()


def main():
    args = parse_args()
    adata = sc.read_h5ad(args.input)

    # Sum the RAW counts (layers["counts"]) within each sample x cluster group
    pb = sc.get.aggregate(adata, by=["sample", "leiden"], func="sum", layer="counts")

    # aggregate() stores the sums in a layer named after the function: "sum"
    counts = pb.layers["sum"]
    if sparse.issparse(counts):
        counts = counts.toarray()

    # One row per gene, one column per sample_cluster group, whole numbers for DESeq2/edgeR
    table = pd.DataFrame(counts, index=pb.obs_names, columns=pb.var_names).T
    table = table.round().astype(int)
    table.to_csv("pseudobulk_counts.csv")
    print(f"Pseudobulk table: {table.shape[0]} genes x {table.shape[1]} groups")


if __name__ == "__main__":
    main()
