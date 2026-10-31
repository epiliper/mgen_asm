#!/usr/bin/env nextflow

include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_mgen_asm_pipeline'
include { PIPELINE_COMPLETION } from './subworkflows/local/utils_nfcore_mgen_asm_pipeline'

include { KRAKEN2_KRAKEN2 as KRAKEN2 } from './modules/nf-core/kraken2/kraken2/main'
include { FASTP } from './modules/nf-core/fastp/main'
include { SCRUBBY_K2 } from './modules/local/scrubby-k2'
include { LIGHTER } from './modules/local/lighter'
include { FLASH } from './modules/local/flash'
include { MEGAHIT } from './modules/local/megahit'

include { MINIMAP2_IDX_ALN_ASM as MINIMAP2_TO_REF1 } from './modules/local/minimap2'

// include { PILON } from './modules/nf-core/pilon/main'

include { KMA_INDEX } from './modules/local/kma/index/main'
include { KMA_INDEX as KMA_INDEX_CHOSEN_REF } from './modules/local/kma/index/main'
include { KMA_INDEX as KMA_INDEX_MGPB_DB } from './modules/local/kma/index/main'
include { KMA_KMA as KMA_ALIGN_DB } from './modules/local/kma/kma/main'
include { KMA_KMA as KMA_ALIGN_CHOSEN } from './modules/local/kma/kma/main'
include { KMA_KMA as KMA_ALIGN_MGPB } from './modules/local/kma/kma/main'

include { SELECT_BEST_KMA_REF } from './modules/local/select_best_kma_ref'
include { SELECT_BEST_KMA_REF as SELECT_KMA_MGPB } from './modules/local/select_best_kma_ref'

include { EXTRACT_BAM_INTERVAL } from './modules/local/extract_bam_interval'
include { FIND_LOCI_BY_PRIMERS } from './modules/local/find_loci_by_primers'

include { IVAR_CONSENSUS as IVAR_CONSENSUS_1 } from './modules/local/ivar_consensus'
include { IVAR_CONSENSUS as IVAR_CONSENSUS_WGS_1 } from './modules/local/ivar_consensus'
include { IVAR_CONSENSUS as IVAR_CONSENSUS_WGS_2 } from './modules/local/ivar_consensus'
include { BAKTA_BAKTA as BAKTA } from './modules/nf-core/bakta/bakta/main'

include { MINIBWA_INDEX } from './modules/nf-core/minibwa/index/main'
include { MINIBWA_MAP } from './modules/local/minibwa_map'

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

    ////////
    // 1. QC
    ////////
    FASTP(main_ch.map { meta, reads -> [meta, reads, params.fastp_adapter_fasta] }, false, false, false)
    FASTP.out.reads.set { main_ch }

    KRAKEN2(main_ch, params.kraken2_db, false, true)
    SCRUBBY_K2(
        main_ch.join(KRAKEN2.out.classified_reads_assignment).join(KRAKEN2.out.report)
    )

    SCRUBBY_K2.out.scrubbed_reads.set { main_ch }

    // create triplet of [meta, paired-end, merged_reads]
    // merged-reads will be empty if we chose not to merge
    if (!params.dont_merge_pairs) {
        FLASH(main_ch)

        FLASH.out.not_combined
            .join(FLASH.out.combined)
            .set { merge_ch }
    }
    else {
        main_ch
            .map { meta, reads ->
                [meta, reads, []]
            }
            .set { merge_ch }
    }


    ////////////////////////////////////////
    // 2. select best reference from ref_db
    ////////////////////////////////////////

    KMA_INDEX([[id: "ref_db"], params.ref_db])
    KMA_ALIGN_DB(merge_ch, KMA_INDEX.out.index)
    SELECT_BEST_KMA_REF(KMA_ALIGN_DB.out.res, params.ref_db)

    //////////////////////////////////////////////////////////////
    // 3. whole genome consensus
    //    round 1: contigs -> chosen ref
    //    round 2: short read polish of round 1 consensus
    //////////////////////////////////////////////////////////////

    MEGAHIT(merge_ch)

    MEGAHIT.out.contigs
        .join(SELECT_BEST_KMA_REF.out.chosen_ref)
        .multiMap { meta, contigs, ref ->
            aln: [meta, contigs, [], ref]
            ref: [meta, ref]
        }
        .set { round1_in_ch }

    MINIMAP2_TO_REF1(round1_in_ch.aln, "contigs_to_ref", "asm10")

    IVAR_CONSENSUS_WGS_1(
        MINIMAP2_TO_REF1.out.bam.join(MINIMAP2_TO_REF1.out.bai).join(round1_in_ch.ref),
        "wgs_round1",
        false,
    )

    IVAR_CONSENSUS_WGS_1.out.consensus.set { consensus_r1_ch }

    MINIBWA_INDEX(consensus_r1_ch)
    MINIBWA_MAP(merge_ch.join(MINIBWA_INDEX.out.index))

    MINIBWA_MAP.out.bam
        .join(MINIBWA_MAP.out.bai)
        .set { round2_bam_ch }

    IVAR_CONSENSUS_WGS_2(
        round2_bam_ch.join(consensus_r1_ch),
        "wgs_round2",
        false,
    )

    IVAR_CONSENSUS_WGS_2.out.consensus.set { consensus_r2_ch }

    //////////////////////////////////////////////////
    // 4. extract loci of interest from the round 2 bam
    //////////////////////////////////////////////////

    // tuple of <loci_name>, <start>, <stop>
    FIND_LOCI_BY_PRIMERS(consensus_r1_ch, params.loci_primers_csv)

    FIND_LOCI_BY_PRIMERS.out.coords
        .splitCsv(header: false, sep: ",", elem: 1)
        .set { loci_coords_ch }

    round2_bam_ch
        .combine(loci_coords_ch, by: 0)
        .map { meta, bam, bai, locus ->
            [meta, bam, bai, locus[0], locus[1], locus[2]]
        }
        .set { extract_in_ch }

    EXTRACT_BAM_INTERVAL(extract_in_ch)
    EXTRACT_BAM_INTERVAL.out.extraction.set { loci_ch }

    // generate consensus sequences and variants for loci of interest
    loci_ch
        .combine(consensus_r1_ch, by: 0)
        .multiMap { meta, locus_name, bam, bai, ref ->
            input: [meta, bam, bai, ref]
            suffix: locus_name
        }
        .set { consensus_in_ch }

    IVAR_CONSENSUS_1(consensus_in_ch.input, consensus_in_ch.suffix, true)

    // BAKTA(consensus_r2_ch, "Mycoplasmoides", "genitalium", params.bakta_db)
}
