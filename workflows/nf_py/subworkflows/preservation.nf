// Nextflow DSL2 subworkflow: PRESERVATION
// Runs module preservation with tumor as reference.

include { MODULE_PRESERVATION } from '../modules/local/module_preservation'

workflow PRESERVATION {
    take:
    ch_ref_filtered   // path: reference condition filtered_q95.tsv
    ch_test_filtered  // path: test condition filtered_q95.tsv
    ch_ref_modules    // path: reference condition modules.tsv
    ch_ref_power      // path: reference condition chosen_power.txt
    ch_config         // path: config/default.yaml

    main:
    MODULE_PRESERVATION(
        ch_ref_filtered,
        ch_test_filtered,
        ch_ref_modules,
        ch_config,
    )

    emit:
    zsummary = MODULE_PRESERVATION.out.zsummary
}
