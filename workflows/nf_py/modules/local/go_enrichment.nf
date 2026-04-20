// Nextflow DSL2 module: GO_ENRICHMENT
// Runs GO enrichment per module.

process GO_ENRICHMENT {
    tag "${condition}"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    tuple val(condition), path(modules)
    tuple val(condition_filtered), path(filtered)
    path config_file

    output:
    tuple val(condition), path("${condition}/enrich/go_*.csv"), emit: go_results

    script:
    """
    python3 ${projectDir}/bin/go_enrichment.py \\
        --modules ${modules} \\
        --filtered ${filtered} \\
        --condition ${condition} \\
        --outdir ${condition}/enrich \\
        --config ${config_file}
    """
}
