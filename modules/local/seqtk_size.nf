process SEQTK_SIZE {
    label "process_single"
    container "quay.io/biocontainers/seqtk:1.5--h577a1d6_1"
    tag "${meta.id}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}_seqtk_size.tsv"), emit: size_tsv

    script:
    """
    seqtk size ${fasta} > ${meta.id}_seqtk_size.tsv
    """
}
