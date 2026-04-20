// Nextflow DSL2 module: TXIMPORT
// Aggregates salmon quant.sf to gene-level counts per condition.

process TXIMPORT {
    tag "${condition}"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    val  condition
    path samplesheet
    path tx2gene
    path config_file

    output:
    tuple val(condition), path("${condition}/counts_gene.tsv"), emit: counts

    script:
    """
    python3 ${projectDir}/bin/tximport.py \\
        --samplesheet ${samplesheet} \\
        --condition ${condition} \\
        --tx2gene ${tx2gene} \\
        --outdir ${condition} \\
        --config ${config_file}
    """
}
