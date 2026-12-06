process MARKERS {
    input:
    path h5ad

    output:
    path "markers_all.csv",     emit: all_markers
    path "markers_top.csv",     emit: top_markers
    path "markers_dotplot.png", emit: dotplot

    script:
    """
    markers.py \\
        --input ${h5ad} \\
        --n-genes ${params.n_markers} \\
        --threads ${task.cpus}
    """
}
