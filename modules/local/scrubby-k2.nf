process SCRUBBY_K2 {
    tag "${meta.id}"
    container "quay.io/epil02/scrubby-k2:0.0.2"
    label "process_medium"

    input:
    tuple val(meta), path(reads), path(k2_reads), path(k2_report)

    output:
    tuple val(meta), path("*scrubbed*.fastq*"), emit: scrubbed_reads

    script:
    def prefix = task.ext.prefix ?: meta.id

    def output = meta.single_end ? "${prefix}_scrubbed.fastq.gz" : "${prefix}_scrubbed_1.fastq.gz ${prefix}_scrubbed_2.fastq.gz"

    def HOST_HUMAN_TAXID = 9606

    """
    scrubby classifier --input ${reads} \\
        --output ${output} \\
        --classifier kraken2 \\
        --reads ${k2_reads} \\
        --report ${k2_report} \\
        --taxa ${HOST_HUMAN_TAXID} \\
        --workdir .
    """
}
