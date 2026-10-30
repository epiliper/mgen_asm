process EXTRACT_BAM_INTERVAL {
    container "quay.io/biocontainers/samtools:1.25--h9dcdb79_0"
    label "process_single"
    tag "${meta.id}"

    input:
    tuple val(meta), path(bam), path(bai), val(locus_name), val(start), val(end)

    output:
    tuple val(meta), val(locus_name), path("${meta.id}_${locus_name}.bam"), path("${meta.id}_${locus_name}.bam.bai"), emit: extraction
    tuple val(meta), val(locus_name), path("${meta.id}_${locus_name}.bed"), emit: clipbbed

    script:
    def clipbed = "${meta.id}_${locus_name}.bed"

    // samtools view -@ ${task.cpus} -hb ${bam} "\${ref}:${interval_str}" > ${meta.id}_${locus_name}.bam
    // samtools index -@ ${task.cpus} ${meta.id}_${locus_name}.bam
    """
    # get first reference (we expect only one in the file)
    ref="\$(samtools view -H ${bam} | grep @SQ | head -n 1 | cut -f 2 | sed 's/^SN://g')"
    len="\$(samtools view -H ${bam} | grep @SQ | head -n 1 | sed -E 's/.*LN:([0-9]+).*/\\1/')"

    printf "\$ref\t0\t${start}\\n" > ${clipbed}
    printf "\$ref\t${end}\t\$len\\n" >> ${clipbed}

    samtools view -@ ${task.cpus} -hb ${bam} "\${ref}:${start}-${end}" |\\
        samtools ampliconclip -@ ${task.cpus} --both-ends --tolerance 0 -b ${clipbed} - > ${meta.id}_${locus_name}.bam && \\
        samtools index -@ ${task.cpus} ${meta.id}_${locus_name}.bam
    """
}
