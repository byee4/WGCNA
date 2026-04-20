// Nextflow DSL2 module: VARIANCE_FILTER
// Filters to top variance_quantile genes.

process VARIANCE_FILTER {
    tag "${condition}"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    tuple val(condition), path(vsd)
    path config_file

    output:
    tuple val(condition), path("${condition}/filtered_q95.tsv"), emit: filtered

    script:
    """
    python3 ${projectDir}/bin/variance_filter.py \\
        --vsd ${vsd} \\
        --condition ${condition} \\
        --outdir ${condition} \\
        --config ${config_file}
    """
}
