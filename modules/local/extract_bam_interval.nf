process EXTRACT_BAM_INTERVAL {
    container "quay.io/biocontainers/samtools:1.25--h9dcdb79_0"
    label "process_single"
    tag "${meta.id}"

    input:
    tuple val(meta), path(bam), path(bai), val(locus_name), val(interval_str)

    output:
    tuple val(meta), val(locus_name), path("${meta.id}_${locus_name}.bam"), path("${meta.id}_${locus_name}.bam.bai"), emit: extraction

    script:
    """
    # get first reference (we expect only one in the file)
    ref="\$(samtools view -H ${bam} | grep @SQ | cut -f 2 | sed 's/^SN://g')"
    samtools view -@ ${task.cpus} -hb ${bam} "\${ref}:${interval_str}" > ${meta.id}_${locus_name}.bam
    samtools index -@ ${task.cpus} ${meta.id}_${locus_name}.bam
    """
}
