#!/usr/bin/env nextflow
// WGCNA pipeline - Nextflow DSL2 (Python)
// Reuses bin/*.py scripts from the Snakemake-Python pipeline.
// Reference: Nguyen & Zeng (2025) Bio-protocol 15(18):e5447.

nextflow.enable.dsl = 2

// ─── Validate parameters ──────────────────────────────────────────────────

if (!params.samplesheet) { error "Parameter --samplesheet is required." }
if (!params.tx2gene)     { error "Parameter --tx2gene is required." }
if (!params.outdir)      { error "Parameter --outdir is required." }

// ─── Include modules ─────────────────────────────────────────────────────────

include { VALIDATE_SAMPLESHEET  } from './modules/local/validate_samplesheet'
include { TXIMPORT              } from './modules/local/tximport'
include { DESEQ2_VST            } from './modules/local/deseq2_vst'
include { VARIANCE_FILTER       } from './modules/local/variance_filter'
include { PICK_SOFT_THRESHOLD   } from './modules/local/pick_soft_threshold'
include { BLOCKWISE_MODULES     } from './modules/local/blockwise_modules'
include { MODULE_EIGENGENES     } from './modules/local/module_eigengenes'
include { EDGE_LIST             } from './modules/local/edge_list'
include { MODULE_PRESERVATION   } from './modules/local/module_preservation'
include { GO_ENRICHMENT         } from './modules/local/go_enrichment'
include { KEGG_ENRICHMENT       } from './modules/local/kegg_enrichment'
include { ENRICHMENT_PLOTS      } from './modules/local/enrichment_plots'

include { CONDITION_PIPELINE    } from './subworkflows/condition_pipeline'
include { PRESERVATION          } from './subworkflows/preservation'

// ─── Main workflow ────────────────────────────────────────────────────────────

workflow {
    ch_samplesheet = Channel.fromPath(params.samplesheet, checkIfExists: true)
    ch_tx2gene     = Channel.fromPath(params.tx2gene, checkIfExists: true)
    ch_config      = Channel.fromPath(params.config ?: "config/default.yaml")

    // Validate samplesheet
    VALIDATE_SAMPLESHEET(ch_samplesheet)
    ch_validated_ss = VALIDATE_SAMPLESHEET.out.validated

    // Fan out to conditions
    ch_conditions = Channel.of("tumor", "normal")

    // Run condition-level pipeline for each condition
    CONDITION_PIPELINE(
        ch_conditions,
        ch_validated_ss,
        ch_tx2gene,
        ch_config,
    )

    // Module preservation (both conditions required)
    PRESERVATION(
        CONDITION_PIPELINE.out.ref_filtered,
        CONDITION_PIPELINE.out.test_filtered,
        CONDITION_PIPELINE.out.ref_modules,
        CONDITION_PIPELINE.out.ref_power,
        ch_config,
    )

    // Enrichment
    GO_ENRICHMENT(
        CONDITION_PIPELINE.out.ref_modules,
        CONDITION_PIPELINE.out.ref_filtered,
        ch_config,
    )
    KEGG_ENRICHMENT(
        CONDITION_PIPELINE.out.ref_modules,
        PRESERVATION.out.zsummary,
        ch_config,
    )
    ENRICHMENT_PLOTS(
        KEGG_ENRICHMENT.out.high
            .mix(KEGG_ENRICHMENT.out.moderate)
            .mix(KEGG_ENRICHMENT.out.low)
            .collect(),
        ch_config,
    )
}
