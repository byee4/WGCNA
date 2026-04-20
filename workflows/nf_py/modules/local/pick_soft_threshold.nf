// Nextflow DSL2 module: PICK_SOFT_THRESHOLD
// Runs WGCNA soft-thresholding power selection.

process PICK_SOFT_THRESHOLD {
    tag "${condition}"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    tuple val(condition), path(filtered)
    path config_file

    output:
    tuple val(condition), path("${condition}/sft_fit.tsv"),      emit: sft_fit
    tuple val(condition), path("${condition}/chosen_power.txt"), emit: chosen_power

    script:
    """
    python3 ${projectDir}/bin/pick_soft_threshold.py \\
        --filtered ${filtered} \\
        --condition ${condition} \\
        --outdir ${condition} \\
        --config ${config_file}
    """
}
