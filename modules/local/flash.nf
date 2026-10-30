process FLASH {
    tag "${meta.id}"
    container "quay.io/epil02/flash:0.0.1"
    label "process_medium"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*flash_R[12]*"), emit: not_combined, optional: true
    tuple val(meta), path("*flash_merged*"), emit: combined, optional: true
    tuple val(meta), path("out.hist"), emit: numeric_hist
    tuple val(meta), path("out.histogram"), emit: visual_hist

    script:
    def MIN_OVERLAP = 30
    def MAX_OVERLAP = 80

    def flash_cmd = """
    flash ${reads} \\
        -m ${MIN_OVERLAP} -M ${MAX_OVERLAP}  \\
        -x 0.15 -z
    """

    def flash_mv_outputs = """
    [ -f out.extendedFrags.fastq.gz ] &&\\
        mv out.extendedFrags.fastq.gz ${meta.id}_flash_merged.fastq.gz

    mv out.notCombined_1.fastq.gz ${meta.id}_flash_R1.fastq.gz
    mv out.notCombined_2.fastq.gz ${meta.id}_flash_R2.fastq.gz
    """

    def cmd = meta.single_end
        ? "cp ${reads} ${meta.id}_flash.fastq.gz"
        : "${flash_cmd}\n${flash_mv_outputs}"

    """
    ${cmd}
    """
}
