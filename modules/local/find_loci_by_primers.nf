process FIND_LOCI_BY_PRIMERS {
    tag "${meta.id}"
    label 'process_single'
    container "quay.io/biocontainers/python:3.14"

    input:
    tuple val(meta), path(consensus)
    path primers_csv

    output:
    tuple val(meta), path("*_loci.csv"), emit: coords, optional: true
    tuple val(meta), path("*_loci_report.tsv"), emit: report, optional: true

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    find_loci_by_primers.py \\
        -c ${consensus} \\
        -p ${primers_csv} \\
        --prefix ${prefix} \\
        --max-mismatch ${params.primer_max_mismatch} \\
        ${args}
    """
}
