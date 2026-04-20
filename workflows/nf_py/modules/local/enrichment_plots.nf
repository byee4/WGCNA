// Nextflow DSL2 module: ENRICHMENT_PLOTS
// Generates dotplots and Venn diagrams from enrichment results.

process ENRICHMENT_PLOTS {
    tag "plots"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    path kegg_csvs
    path config_file

    output:
    path "enrich/*.png", emit: plots

    script:
    """
    python3 ${projectDir}/bin/enrichment_plots.py \\
        --kegg-dir . \\
        --outdir enrich \\
        --config ${config_file}
    """
}
