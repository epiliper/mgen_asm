process LIGHTER {
    tag "${meta.id}"
    label "process_medium"
    container ""

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*cor*.fastq*"), emit: corrected_fastqs

    script:
    def MGEN_GENOME_SIZE_EST = 580000

    def input = meta.single_end ? "-r ${reads}" : "-r ${reads[0]} -r ${reads[1]}"
    """

    lighter -od . ${input} \\
    -K 32 -t ${task.cpus} ${MGEN_GENOME_SIZE_EST} \\
    -maxcor 1 \\
    -zlib 4 

    mv R1.cor.fastq.gz ${meta.id}_cor_R1.fastq.gz
    mv R2.cor.fastq.gz ${meta.id}_cor_R2.fastq.gz
    """
}
