#!/bin/bash
#SBATCH --job-name=sc-integrate-nf
#SBATCH --partition=short
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=sc-integrate-nf_%j.log

# Head job for Northeastern's Explorer cluster. It only coordinates:
# with -profile slurm, Nextflow submits every pipeline step as its own SLURM job.

# Java for Nextflow, from the cluster's module system
module load OpenJDK 2>/dev/null || module load openjdk

# Nextflow 25.10 or newer, installed in ~/.local/bin
export PATH="$HOME/.local/bin:$PATH"

# Keep converted Apptainer images in one cache so later runs reuse them
export NXF_SINGULARITY_CACHEDIR="${HOME}/nf-singularity-cache"

nextflow run main.nf -profile test,singularity,slurm "$@"
