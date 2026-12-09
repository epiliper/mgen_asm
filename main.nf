#!/usr/bin/env nextflow

include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_mgen_asm_pipeline'
include { PIPELINE_COMPLETION } from './subworkflows/local/utils_nfcore_mgen_asm_pipeline'

include { KRAKEN2_KRAKEN2 as KRAKEN2 } from './modules/nf-core/kraken2/kraken2/main'
include { FASTP } from './modules/nf-core/fastp/main'
include { SCRUBBY_K2 } from './modules/local/scrubby-k2'
include { LIGHTER } from './modules/local/lighter'
include { FLASH } from './modules/local/flash'
include { MEGAHIT } from './modules/local/megahit'

include { MINIMAP2_IDX_ALN_ASM as MINIMAP2_TO_REF } from './modules/local/minimap2'

include { KMA_INDEX } from './modules/local/kma/index/main'
include { KMA_INDEX as KMA_INDEX_CHOSEN_REF } from './modules/local/kma/index/main'
include { KMA_INDEX as KMA_INDEX_MGPB_DB } from './modules/local/kma/index/main'
include { KMA_KMA as KMA_ALIGN_DB } from './modules/local/kma/kma/main'
include { KMA_KMA as KMA_ALIGN_CHOSEN } from './modules/local/kma/kma/main'
include { KMA_KMA as KMA_ALIGN_MGPB } from './modules/local/kma/kma/main'

include { SAMTOOLS_COVERAGE as SAMTOOLS_COVERAGE_1 } from './modules/local/samtools_coverage'
include { SAMTOOLS_COVERAGE as SAMTOOLS_COVERAGE_2 } from './modules/local/samtools_coverage'

include { SELECT_BEST_KMA_REF } from './modules/local/select_best_kma_ref'
include { SELECT_BEST_KMA_REF as SELECT_KMA_MGPB } from './modules/local/select_best_kma_ref'

include { EXTRACT_BAM_INTERVAL } from './modules/local/extract_bam_interval'
include { FIND_LOCI_BY_PRIMERS } from './modules/local/find_loci_by_primers'

include { IVAR_CONSENSUS as IVAR_CONSENSUS_LOCI } from './modules/local/ivar_consensus'
include { IVAR_CONSENSUS as IVAR_CONSENSUS_WGS_1 } from './modules/local/ivar_consensus'
include { IVAR_CONSENSUS as IVAR_CONSENSUS_WGS_2 } from './modules/local/ivar_consensus'

include { RGI_MAIN } from './modules/nf-core/rgi/main/main'

include { MINIBWA_INDEX } from './modules/nf-core/minibwa/index/main'
include { MINIBWA_MAP } from './modules/local/minibwa_map'

include { MINIBWA_INDEX as MINIBWA_INDEX_POLISHING_PHASE } from './modules/nf-core/minibwa/index/main'
include { MINIBWA_MAP as MINIBWA_MAP_POLISHING_PHASE } from './modules/local/minibwa_map'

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

    MINIMAP2_TO_REF(round1_in_ch.aln, "contigs_to_ref", "asm10")

    SAMTOOLS_COVERAGE_1(MINIMAP2_TO_REF.out.bam)
    SAMTOOLS_COVERAGE_1.out.tsv
        .map { meta, tsv ->
            def row = tsv.splitCsv(header: true, sep: "\t")
            def percent_cov = row["coverage"][0]
            [meta, percent_cov]
        }
        .set { cov_ch }


    // A. we attempt to make whole genome consensus for high(er) coverage samples
    /////////////////////////////////////////////////////////////////////////////
    def denovo_ch = cov_ch.filter { _meta, cov -> cov.toFloat() >= 10.0 }.map { meta, _cov -> [meta] }
    IVAR_CONSENSUS_WGS_1(
        denovo_ch.join(MINIMAP2_TO_REF.out.bam).join(MINIMAP2_TO_REF.out.bai).join(round1_in_ch.ref).map { meta, bam, bai, ref ->
            [meta, "denovo1", bam, bai, ref]
        },
        false,
    )

    MINIBWA_INDEX_POLISHING_PHASE(IVAR_CONSENSUS_WGS_1.out.consensus)
    MINIBWA_MAP_POLISHING_PHASE(merge_ch.join(MINIBWA_INDEX_POLISHING_PHASE.out.index).map { meta, paired, single, suffix, index -> [meta, suffix, paired, single, index] })

    IVAR_CONSENSUS_WGS_2(
        MINIBWA_MAP_POLISHING_PHASE.out.bam.join(MINIBWA_MAP_POLISHING_PHASE.out.bai, by: [0, 1]).join(IVAR_CONSENSUS_WGS_1.out.consensus, by: [0, 1]).map { meta, _suffix, bam, bai, ref ->
            [meta, "denovo2", bam, bai, ref]
        },
        false,
    )
    ////////////////////////////////////////////////////////////////////////////////


    // B. for lower coverage samples, just map to chosen reference
    //////////////////////////////////////////////////////////////
    def ref_guided_ch = cov_ch.filter { _meta, cov -> cov.toFloat() < 10.0 }.map { meta, _cov -> [meta] }
    MINIBWA_INDEX(ref_guided_ch.join(SELECT_BEST_KMA_REF.out.chosen_ref).map { meta, chosen_ref -> [meta, "db_ref", chosen_ref] })
    MINIBWA_MAP(merge_ch.join(MINIBWA_INDEX.out.index).map { meta, paired, single, suffix, index -> [meta, suffix, paired, single, index] })

    def high_cov = MINIBWA_MAP_POLISHING_PHASE.out.bam
        .join(MINIBWA_MAP_POLISHING_PHASE.out.bai, by: [0, 1])
        .join(IVAR_CONSENSUS_WGS_1.out.consensus, by: [0, 1])
        .map { meta, _suffix, bam, bai, ref -> [meta, bam, bai, ref] }

    def low_cov = MINIBWA_MAP.out.bam
        .join(MINIBWA_MAP.out.bai, by: [0, 1])
        .map { meta, _suffix, bam, bai -> [meta, bam, bai] }
        .join(SELECT_BEST_KMA_REF.out.chosen_ref)

    high_cov.concat(low_cov).set { loci_extract_in }
    ////////////////////////////////////////////////////////////////////////////////


    //////////////////////////////
    // 4. extract loci of interest
    //////////////////////////////

    // tuple of <loci_name>, <start>, <stop>
    FIND_LOCI_BY_PRIMERS(loci_extract_in.map { meta, _bam, _bai, ref -> [meta, ref] }, params.loci_primers_csv)

    FIND_LOCI_BY_PRIMERS.out.coords
        .splitCsv(header: false, sep: ",", elem: 1)
        .set { loci_coords_ch }

    loci_extract_in
        .combine(loci_coords_ch, by: 0)
        .map { meta, bam, bai, _ref, locus ->
            [meta, bam, bai, locus[0], locus[1], locus[2]]
        }
        .set { extract_in_ch }

    EXTRACT_BAM_INTERVAL(extract_in_ch)

    // generate consensus sequences and variants for loci of interest
    // also, add a locus-specific field to <meta>
    EXTRACT_BAM_INTERVAL.out.extraction
        .combine(loci_extract_in, by: 0)
        .map { meta, locus_name, extract_bam, extract_bai, _whole_bam, _whole_bai, ref ->
            [meta, locus_name, extract_bam, extract_bai, ref]
        }
        .set { consensus_in_ch }

    IVAR_CONSENSUS_LOCI(consensus_in_ch, true)

    RGI_MAIN(IVAR_CONSENSUS_WGS_2.out.consensus.map { meta, _tag, consensus -> [meta, consensus] }, params.card_db, [])
}
