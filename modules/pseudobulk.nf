process PSEUDOBULK {
    input:
    path h5ad

    output:
    path "pseudobulk_counts.csv", emit: counts

    script:
    """
    pseudobulk.py --input ${h5ad}
    """
}
