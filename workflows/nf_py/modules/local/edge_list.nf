// Nextflow DSL2 module: EDGE_LIST
// Derives Cytoscape-ready edge and node lists from TOM.

process EDGE_LIST {
    tag "${condition}"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    tuple val(condition), path(tom)
    tuple val(condition_mod), path(modules)
    path config_file

    output:
    tuple val(condition), path("${condition}/edge_list.tsv"), emit: edges
    tuple val(condition), path("${condition}/node_list.tsv"), emit: nodes

    script:
    """
    python3 ${projectDir}/bin/edge_list.py \\
        --tom ${tom} \\
        --modules ${modules} \\
        --condition ${condition} \\
        --outdir ${condition} \\
        --config ${config_file}
    """
}
