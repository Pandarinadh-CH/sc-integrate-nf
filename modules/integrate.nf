process INTEGRATE {
    input:
    path h5ads

    output:
    path "integrated.h5ad",      emit: h5ad
    path "umap_integration.png", emit: plot
    path "qc_summary.csv",       emit: qc_summary

    script:
    """
    integrate.py \\
        --inputs ${h5ads} \\
        --n-hvg ${params.n_hvg} \\
        --n-pcs ${params.n_pcs} \\
        --resolution ${params.resolution} \\
        --threads ${task.cpus}
    """
}
