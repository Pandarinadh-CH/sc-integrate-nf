# sc-integrate-nf

[![CI](https://github.com/Pandarinadh-CH/sc-integrate-nf/actions/workflows/ci.yml/badge.svg)](https://github.com/Pandarinadh-CH/sc-integrate-nf/actions/workflows/ci.yml)

A small, reproducible [Nextflow](https://www.nextflow.io/) DSL2 pipeline for single-cell RNA-seq: per-sample quality control, Harmony batch integration, Leiden clustering, marker-gene detection and pseudobulk aggregation. Every step runs in a container, so the same command works on a laptop, in GitHub Actions and on a SLURM cluster.

## Pipeline

```mermaid
flowchart LR
    S[/samplesheet.csv/] --> Q1[QC · sample 1]
    S --> Q2[QC · sample 2]
    Q1 --> I[INTEGRATE<br/>normalize · HVG · PCA<br/>Harmony · UMAP · Leiden]
    Q2 --> I
    I --> M[MARKERS<br/>Wilcoxon per cluster]
    I --> P[PSEUDOBULK<br/>raw counts per sample × cluster]
    I --> P[PSEUDOBULK<br/>raw counts per sample × cluster]
```

| Step | What it does | Runs |
|---|---|---|
| `QC` | Reads a 10x `.h5` matrix, computes genes, UMIs and % mitochondrial counts per cell, plots them with the cut-offs, and filters low-quality cells | Once per sample, in parallel |
| `INTEGRATE` | Merges samples, normalizes, picks highly variable genes, runs PCA, corrects batch effects with Harmony, then builds before/after UMAPs and Leiden clusters | Once, after every sample finishes QC |
| `MARKERS` | Ranks marker genes for every cluster (Wilcoxon) and draws a dot plot | Once |
| `PSEUDOBULK` | Adds up raw counts for every sample and cluster into a genes × groups table, ready for DESeq2 or edgeR | Once, next to MARKERS |
| `PSEUDOBULK` | Adds up raw counts for every sample and cluster into a genes × groups table, ready for DESeq2 or edgeR | Once, next to MARKERS |

## Quick start

You need Nextflow 25.10 or later and Docker (or Apptainer/Singularity).

```bash
nextflow run Pandarinadh-CH/sc-integrate-nf -r v0.1.0 -profile test,docker
```

The `test` profile runs two public 10x Genomics datasets: about 1,000 PBMCs from one healthy donor, sequenced once with v2 and once with v3 chemistry. The cells are the same, so any separation between the two samples before integration is a technical batch effect, which makes the pair a clean test of Harmony.

## Input

A CSV samplesheet with one row per sample. `h5` can be a local path or a URL to a Cell Ranger `filtered_feature_bc_matrix.h5`.

```csv
sample,h5
pbmc_1k_v2,https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v2/pbmc_1k_v2_filtered_feature_bc_matrix.h5
pbmc_1k_v3,https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.h5
```

```bash
nextflow run main.nf -profile docker --input my_samplesheet.csv
```

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `--input` | none | Samplesheet CSV with columns `sample,h5` |
| `--min_genes` | 200 | Drop cells with fewer detected genes |
| `--max_genes` | 5000 | Drop cells with more detected genes (likely doublets) |
| `--max_pct_mt` | 20 | Drop cells above this % of mitochondrial counts |
| `--n_hvg` | 2000 | Highly variable genes used for PCA |
| `--n_pcs` | 30 | Principal components |
| `--resolution` | 0.5 | Leiden resolution (higher gives more clusters) |
| `--n_markers` | 5 | Marker genes per cluster in the top table and dot plot |

## Output

```
results/
├── qc/            per-sample QC plots and qc_summary.csv (cells before/after filtering)
├── integration/   integrated.h5ad and umap_integration.png
├── markers/       markers_all.csv, markers_top.csv and markers_dotplot.png
└── pseudobulk/    pseudobulk_counts.csv (raw counts, genes × sample_cluster groups)
└── pseudobulk/    pseudobulk_counts.csv (raw counts, genes × sample_cluster groups)
```

`integrated.h5ad` keeps raw counts in `layers["counts"]`, log-normalized values in `X`, both UMAPs in `obsm` and cluster labels in `obs["leiden"]`.

## Example result

![UMAP before and after Harmony, and Leiden clusters](docs/images/umap_integration.png)

## Running on a SLURM cluster

Profiles combine, so the same pipeline runs on HPC with Apptainer/Singularity and SLURM:

```bash
sbatch run_explorer.sh           # Northeastern Explorer example; change the partition for other clusters
sbatch run_explorer.sh -resume   # continue a run that stopped part-way
```

Nextflow submits each step as its own SLURM job; the small head job only coordinates them.

Tested on the Explorer cluster at Northeastern University (SLURM + Apptainer). Its pseudobulk counts matched the Docker run in GitHub Codespaces.

## Software

Scanpy, harmonypy, python-igraph and leidenalg, in one container built with [Seqera Containers](https://seqera.io/containers/). The exact image is pinned in `nextflow.config`.

## Test data

10x Genomics, *1k PBMCs from a Healthy Donor* (v2 and v3 chemistry), licensed under CC BY 4.0.

## Author

Pandarinadh Chadarajupalli
