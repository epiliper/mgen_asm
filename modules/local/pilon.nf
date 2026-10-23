process PILON {
        tag "$meta.id"
        container ""
        label "process_high"

        input:
        tuple val(meta), path(contigs), path(bam)

        output:
        tuple val(meta), path()

    }
