#!/usr/bin/env nextflow

include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_mgen_asm_pipeline'
include { PIPELINE_COMPLETION } from './subworkflows/local/utils_nfcore_mgen_asm_pipeline'

include { KRAKEN2_KRAKEN2 as KRAKEN2 } from './modules/nf-core/kraken2/kraken2/main'
include { FASTP } from './modules/nf-core/fastp/main'
include { SCRUBBY_K2 } from './modules/local/scrubby-k2'
include { LIGHTER } from './modules/local/lighter'
include { FLASH } from './modules/local/flash'
include { MEGAHIT } from './modules/local/megahit'

include { MINIMAP2_IDX_ALN_ASM as MINIMAP2_TO_CONTIGS } from './modules/local/minimap2'
include { MINIMAP2_IDX_ALN_ASM as MINIMAP2_TO_REF1 } from './modules/local/minimap2'
include { MINIMAP2_IDX_ALN_ASM as MINIMAP2_TO_REF2 } from './modules/local/minimap2'

include { PILON } from './modules/nf-core/pilon/main'

include { KMA_INDEX } from './modules/local/kma/index/main'
include { KMA_KMA as KMA } from './modules/local/kma/kma/main'
include { SELECT_BEST_KMA_REF } from './modules/local/select_best_kma_ref'

include { IVAR_CONSENSUS as IVAR_CONSENSUS_1 } from './modules/local/ivar_consensus'
include { IVAR_CONSENSUS as IVAR_CONSENSUS_2 } from './modules/local/ivar_consensus'

include { BAKTA_BAKTA as BAKTA } from './modules/nf-core/bakta/bakta/main'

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

    /////////
    // 1. QC
    ////////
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

    //////////////////////////////////////////////
    // 2. create contigs and select best reference
    //////////////////////////////////////////////
    MEGAHIT(merge_ch)
    MINIMAP2_TO_CONTIGS(main_ch.join(MEGAHIT.out.contigs), "to_contigs")

    PILON(
        MEGAHIT.out.contigs.join(MINIMAP2_TO_CONTIGS.out.bam).join(MINIMAP2_TO_CONTIGS.out.bai),
        "frags",
    )

    //////////////////////////////////
    // 3. create full reference genome
    //////////////////////////////////
    KMA_INDEX(params.ref_db)
    KMA(PILON.out.improved_assembly, KMA_INDEX.out.index)
    SELECT_BEST_KMA_REF(KMA.out.res, params.ref_db)

    // round 1
    MINIMAP2_TO_REF1(PILON.out.improved_assembly.join(SELECT_BEST_KMA_REF.out.chosen_ref), "to_ref")

    IVAR_CONSENSUS_1(
        MINIMAP2_TO_REF1.out.bam.join(MINIMAP2_TO_REF1.out.bai).join(SELECT_BEST_KMA_REF.out.chosen_ref)
    )

    // round 2
    MINIMAP2_TO_REF2(main_ch.join(SELECT_BEST_KMA_REF.out.chosen_ref), "to_ref")

    IVAR_CONSENSUS_2(
        MINIMAP2_TO_REF2.out.bam.join(MINIMAP2_TO_REF2.out.bai).join(IVAR_CONSENSUS_1.out.consensus)
    )

    ///////////////////////
    // 3. genome annotation
    ///////////////////////
    BAKTA(IVAR_CONSENSUS_2.out.consensus, "Mycoplasmoides genitalium", params.bakta_db)
}
