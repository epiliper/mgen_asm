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
include { KMA_INDEX as KMA_INDEX_CHOSEN_REF } from './modules/local/kma/index/main'
include { KMA_INDEX as KMA_INDEX_MGPB_DB } from './modules/local/kma/index/main'
include { KMA_KMA as KMA_ALIGN_DB } from './modules/local/kma/kma/main'
include { KMA_KMA as KMA_ALIGN_CHOSEN } from './modules/local/kma/kma/main'
include { KMA_KMA as KMA_ALIGN_MGPB } from './modules/local/kma/kma/main'

include { SELECT_BEST_KMA_REF } from './modules/local/select_best_kma_ref'
include { SELECT_BEST_KMA_REF as SELECT_KMA_MGPB } from './modules/local/select_best_kma_ref'

include { EXTRACT_BAM_INTERVAL } from './modules/local/extract_bam_interval'

include { IVAR_CONSENSUS as IVAR_CONSENSUS_1 } from './modules/local/ivar_consensus'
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


    ////////////////////////////////////////////////////////
    // 2. align to ref and extract genes of interest + reads
    ////////////////////////////////////////////////////////

    KMA_INDEX([[id: "ref_db"], params.ref_db])
    KMA_ALIGN_DB(merge_ch, KMA_INDEX.out.index)
    SELECT_BEST_KMA_REF(KMA_ALIGN_DB.out.res, params.ref_db)

    KMA_INDEX_CHOSEN_REF(SELECT_BEST_KMA_REF.out.chosen_ref)

    merge_ch
        .join(KMA_INDEX_CHOSEN_REF.out.index)
        .multiMap { meta, paired, single, index ->
            reads: [meta, paired, single]
            index: [meta, index]
        }
        .set { kma_in_ch }

    // align reads to chosen reference, and extract genes based on rough genomic coordinate intervals
    KMA_ALIGN_CHOSEN(kma_in_ch.reads, kma_in_ch.index)

    // extract
    // tuple of <loci_name>, <start>, <stop>
    loci_ch = channel.fromPath(params.loci_csv).splitCsv(header: false, sep: ",")
    EXTRACT_BAM_INTERVAL(KMA_ALIGN_CHOSEN.out.sam.combine(loci_ch))
    EXTRACT_BAM_INTERVAL.out.extraction.set { loci_ch }

    // 2. generate consensus sequences and variants for loci of interest
    loci_ch
        .combine(SELECT_BEST_KMA_REF.out.chosen_ref, by: 0)
        .multiMap { meta, locus_name, bam, bai, ref ->
            input: [meta, bam, bai, ref]
            suffix: locus_name
        }
        .set { consensus_in_ch }

    IVAR_CONSENSUS_1(consensus_in_ch.input, consensus_in_ch.suffix, true)

    //////////////////////////////////////////////////////////////
    // 3. generate contigs and do denovo-assembly of entire genome
    //////////////////////////////////////////////////////////////

    MEGAHIT(merge_ch)
    MINIBWA_INDEX(MEGAHIT.out.contigs)
    MINIBWA_MAP(merge_ch.join(MINIBWA_INDEX.out.index))
    // MINIMAP2_TO_CONTIGS(merge_ch.join(MEGAHIT.out.contigs), "to_contigs")

    PILON(
        MEGAHIT.out.contigs.join(MINIBWA_MAP.out.bam).join(MINIBWA_MAP.out.bai),
        "bam",
    )


    BAKTA(PILON.out.improved_assembly, "Mycoplasmoides", "genitalium", params.bakta_db)
}
