process LIGHTER {
    tag "${meta.id}"
    label "process_medium"
    container "quay.io/epil02/lighter:0.0.1"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*cor*.fastq*"), emit: corrected_fastqs

    script:
    def MGEN_GENOME_SIZE_EST = 580000
    def MGEN_DEFAULT_KMER_SIZE = 17

    // we need to rename inputs, since lighter bases output file names on those
    def input = meta.single_end ? "${meta.id}_in.fastq.gz" : ["${meta.id}_in_R1.fastq.gz", "${meta.id}_in_R2.fastq.gz"]
    def symlink = meta.single_end ? "ln -s ${reads} ${input}" : "ln -s ${reads[0]} ${input[0]}; ln -s ${reads[1]} ${input[1]}"
    def lighter_input = meta.single_end ? "-r ${input}" : "-r ${input[0]} -r ${input[1]}"

    // 1. expected lighter output filenames
    def lighter_raw_output = meta.single_end ? "${meta.id}_in.cor.fq.gz" : ["${meta.id}_in_R1.cor.fq.gz", "${meta.id}_in_R2.cor.fq.gz"]

    // 2. files we want the pipeline to emit
    def final_outputs = meta.single_end ? "${meta.id}_cor.fastq.gz" : ["${meta.id}_cor_R1.fastq.gz", "${meta.id}_cor_R2.fastq.gz"]

    // 3. rename expected lighter outputs
    def mv_outputs = meta.single_end ? "mv ${lighter_raw_output} ${final_outputs}" : "mv ${lighter_raw_output[0]} ${final_outputs[0]}; mv ${lighter_raw_output[1]} ${final_outputs[1]}"


    """
    ${symlink}

    lighter ${lighter_input} \\
        -t ${task.cpus} \\
        -K ${MGEN_DEFAULT_KMER_SIZE} ${MGEN_GENOME_SIZE_EST} \\
        -maxcor 1 \\
        -zlib 4 

    ${mv_outputs}
    """
}
