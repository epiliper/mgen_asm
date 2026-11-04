process SAMTOOLS_COVERAGE {
    label "process_single"
    tag "${meta.id}"
    container "quay.io/biocontainers/samtools:1.25--h9dcdb79_0"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}_coverage.tsv"), emit: tsv

    script:
    """
    samtools coverage ${bam} > ${meta.id}_coverage.tsv
    """
}
