// Nextflow DSL2 subworkflow: CONDITION_PIPELINE
// Runs all per-condition steps: tximport -> VST -> filter -> SFT -> modules -> eigengenes -> edges.

include { TXIMPORT            } from '../modules/local/tximport'
include { DESEQ2_VST          } from '../modules/local/deseq2_vst'
include { VARIANCE_FILTER     } from '../modules/local/variance_filter'
include { PICK_SOFT_THRESHOLD } from '../modules/local/pick_soft_threshold'
include { BLOCKWISE_MODULES   } from '../modules/local/blockwise_modules'
include { MODULE_EIGENGENES   } from '../modules/local/module_eigengenes'
include { EDGE_LIST           } from '../modules/local/edge_list'

workflow CONDITION_PIPELINE {
    take:
    ch_condition    // val: "tumor" or "normal"
    ch_samplesheet  // path: validated_samplesheet.tsv
    ch_tx2gene      // path: tx2gene file
    ch_config       // path: config/default.yaml

    main:
    // Combine condition with static inputs
    ch_tximport_input = ch_condition.combine(ch_samplesheet).combine(ch_tx2gene).combine(ch_config)

    TXIMPORT(
        ch_tximport_input.map { cond, ss, tx2g, cfg -> [cond, ss, tx2g, cfg] }
            .multiMap { cond, ss, tx2g, cfg ->
                condition: cond
                samplesheet: ss
                tx2gene: tx2g
                config: cfg
            }
    )

    // Chain steps
    DESEQ2_VST(TXIMPORT.out.counts, ch_config)
    VARIANCE_FILTER(DESEQ2_VST.out.vsd, ch_config)
    PICK_SOFT_THRESHOLD(VARIANCE_FILTER.out.filtered, ch_config)
    BLOCKWISE_MODULES(
        VARIANCE_FILTER.out.filtered,
        PICK_SOFT_THRESHOLD.out.chosen_power,
        ch_config,
    )
    MODULE_EIGENGENES(
        VARIANCE_FILTER.out.filtered,
        BLOCKWISE_MODULES.out.modules,
        ch_config,
    )
    EDGE_LIST(
        BLOCKWISE_MODULES.out.tom,
        BLOCKWISE_MODULES.out.modules,
        ch_config,
    )

    emit:
    ref_filtered = VARIANCE_FILTER.out.filtered
        .filter { cond, _f -> cond == params.preservation_reference ?: "tumor" }
        .map { _cond, f -> f }
    test_filtered = VARIANCE_FILTER.out.filtered
        .filter { cond, _f -> cond != params.preservation_reference ?: "tumor" }
        .map { _cond, f -> f }
    ref_modules = BLOCKWISE_MODULES.out.modules
        .filter { cond, _m -> cond == params.preservation_reference ?: "tumor" }
        .map { _cond, m -> m }
    ref_power = PICK_SOFT_THRESHOLD.out.chosen_power
        .filter { cond, _p -> cond == params.preservation_reference ?: "tumor" }
        .map { _cond, p -> p }
}
