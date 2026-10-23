#!/usr/bin/env nextflow

include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_mgen_asm_pipeline'
include { PIPELINE_COMPLETION } from './subworkflows/local/utils_nfcore_mgen_asm_pipeline'

include { KRAKEN2_KRAKEN2 as KRAKEN2 } from './modules/nf-core/kraken2/kraken2/main'
include { FASTP } from './modules/nf-core/fastp/main'
include { SCRUBBY_K2 } from './modules/local/scrubby-k2'
include { LIGHTER } from './modules/local/lighter'
include { FLASH } from './modules/local/flash'
include { MEGAHIT } from './modules/local/megahit'
include { MINIMAP2_IDX_ALN_ASM } from './modules/local/minimap2'

workflow {
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    PIPELINE_INITIALISATION.out.samplesheet.set { main_ch }

    FASTP(main_ch, false, false, true)
    FASTP.out.reads.set { main_ch }

    KRAKEN2(main_ch, params.kraken2_db, false, false)
    SCRUBBY_K2(
        main_ch.join(KRAKEN2.out.classified_reads_assignment).join(KRAKEN2.out.report)
    )

    SCRUBBY_K2.out.scrubbed_reads.set { main_ch }

    LIGHTER(main_ch)

    // create triplet of [meta, paired-end, merged_reads]
    // merged-reads will be empty if we chose not to merge
    if (params.merge_pairs) {
        FLASH(LIGHTER.out.corrected_fastqs)

        FLASH.out.not_combined
            .join(FLASH.out.combined)
            .set { merge_ch }
    }
    else {
        LIGHTER.out.corrected_fastqs
            .map { meta, reads ->
                [meta, reads, []]
            }
            .set { merge_ch }
    }

    MEGAHIT(merge_ch)
    MINIMAP2_IDX_ALN_ASM(main_ch.join(MEGAHIT.out.contigs), "to_contigs")
}
