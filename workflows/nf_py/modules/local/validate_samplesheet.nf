// Nextflow DSL2 module: VALIDATE_SAMPLESHEET
// Runs bin/validate_samplesheet.py

process VALIDATE_SAMPLESHEET {
    tag "validate"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    path samplesheet

    output:
    path "validated_samplesheet.tsv", emit: validated

    script:
    """
    python3 ${projectDir}/bin/validate_samplesheet.py \\
        --samplesheet ${samplesheet} \\
        --input-root / \\
        --conditions tumor,normal \\
        --output validated_samplesheet.tsv
    """
}
