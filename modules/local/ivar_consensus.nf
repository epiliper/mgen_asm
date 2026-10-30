process IVAR_CONSENSUS {
    tag "${meta.id}"
    label 'process_high'
    container 'quay.io/biocontainers/ivar:1.4--h6b7c446_1'

    input:
    tuple val(meta), path(bam), path(bai), path(ref)
    val suffix

    output:
    tuple val(meta), path("*.fa"), optional: true, emit: consensus
    tuple val(meta), path("*.qual.txt"), optional: true, emit: qual
    tuple val(meta), path("*.mpileup"), optional: true, emit: mpileup

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ? task.ext.prefix + "_${suffix}" : meta.id + "_${suffix}"

    // {
    //     head -n 1 "${prefix}.fa"
    //     tail -n +2 "${prefix}.fa" | tr -d '\n' | sed 's/^N*//; s/N*\$//'
    //     printf '\n'
    // } > "${prefix}_trimmed.fa"

    """

    samtools \\
        mpileup \\
        --reference ${ref} \\
        ${args2} \\
        ${bam} \\
        | ivar \\
            consensus \\
            ${args} \\
            -p ${prefix} \\
            -i ${prefix}

    # mv -f "${prefix}_trimmed.fa" "${prefix}.fa"
    """
}
