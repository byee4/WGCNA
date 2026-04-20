// Nextflow DSL2 module: KEGG_ENRICHMENT
// Runs KEGG enrichment grouped by preservation class.

process KEGG_ENRICHMENT {
    tag "kegg"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    tuple val(condition), path(modules)
    path zsummary
    path config_file

    output:
    path "enrich/kegg_high.csv",     emit: high
    path "enrich/kegg_moderate.csv", emit: moderate
    path "enrich/kegg_low.csv",      emit: low

    script:
    """
    python3 ${projectDir}/bin/kegg_enrichment.py \\
        --modules ${modules} \\
        --zsummary ${zsummary} \\
        --outdir enrich \\
        --config ${config_file}
    """
}
