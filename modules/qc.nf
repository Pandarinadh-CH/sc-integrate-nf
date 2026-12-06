process QC {
    tag "${sample}"

    input:
    tuple val(sample), path(h5)

    output:
    path "${sample}.qc.h5ad", emit: h5ad
    path "${sample}_qc.png",  emit: plot

    script:
    """
    qc.py \\
        --input ${h5} \\
        --sample ${sample} \\
        --min-genes ${params.min_genes} \\
        --max-genes ${params.max_genes} \\
        --max-pct-mt ${params.max_pct_mt} \\
        --threads ${task.cpus}
    """
}
