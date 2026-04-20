// Nextflow DSL2 module: MODULE_PRESERVATION
// Computes module preservation Zsummary (tumor as reference).

process MODULE_PRESERVATION {
    tag "preservation"
    container params.container_py ?: "docker://wgcnax/py:0.1"

    input:
    path ref_filtered
    path test_filtered
    path ref_modules
    path config_file

    output:
    path "preservation_zsummary.tsv", emit: zsummary

    script:
    """
    python3 ${projectDir}/bin/module_preservation.py \\
        --ref-filtered ${ref_filtered} \\
        --test-filtered ${test_filtered} \\
        --ref-modules ${ref_modules} \\
        --outdir . \\
        --config ${config_file}
    """
}
