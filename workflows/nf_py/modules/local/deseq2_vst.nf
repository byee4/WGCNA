// Nextflow DSL2 module: DESEQ2_VST
// Applies DESeq2 size-factor normalization and VST.

process DESEQ2_VST {
    tag "${condition}"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    tuple val(condition), path(counts)
    path config_file

    output:
    tuple val(condition), path("${condition}/normalized_vsd.tsv"), emit: vsd

    script:
    """
    python3 ${projectDir}/bin/deseq2_vst.py \\
        --counts ${counts} \\
        --condition ${condition} \\
        --outdir ${condition} \\
        --config ${config_file}
    """
}
