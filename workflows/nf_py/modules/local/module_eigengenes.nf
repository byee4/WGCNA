// Nextflow DSL2 module: MODULE_EIGENGENES
// Computes module eigengenes (PC1 per module).

process MODULE_EIGENGENES {
    tag "${condition}"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    tuple val(condition), path(filtered)
    tuple val(condition_mod), path(modules)
    path config_file

    output:
    tuple val(condition), path("${condition}/module_eigengenes.tsv"), emit: eigengenes

    script:
    """
    python3 ${projectDir}/bin/module_eigengenes.py \\
        --filtered ${filtered} \\
        --modules ${modules} \\
        --condition ${condition} \\
        --outdir ${condition} \\
        --config ${config_file}
    """
}
