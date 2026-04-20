// Nextflow DSL2 module: BLOCKWISE_MODULES
// Constructs blockwise co-expression network and detects modules.

process BLOCKWISE_MODULES {
    tag "${condition}"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    tuple val(condition), path(filtered)
    tuple val(condition_power), path(chosen_power)
    path config_file

    output:
    tuple val(condition), path("${condition}/modules.tsv"),  emit: modules
    tuple val(condition), path("${condition}/TOM.npy"),      emit: tom

    script:
    """
    python3 ${projectDir}/bin/blockwise_modules.py \\
        --filtered ${filtered} \\
        --condition ${condition} \\
        --outdir ${condition} \\
        --config ${config_file}
    """
}
