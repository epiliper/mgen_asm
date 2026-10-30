process MEGAHIT {
    tag "${meta.id}"
    label "process_high"
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f2/f2cb827988dca7067ff8096c37cb20bc841c878013da52ad47a50865d54efe83/data'
        : 'community.wave.seqera.io/library/megahit_pigz:87a590163e594224'}"

    input:
    tuple val(meta), path(paired_end), path(single_end)

    output:
    tuple val(meta), path("megahit/*.contigs.fa"), emit: contigs
    tuple val(meta), path("megahit/intermediate_contigs/k*.contigs.fa"), emit: k_contigs
    tuple val(meta), path("megahit/intermediate_contigs/k*.addi.fa"), emit: addi_contigs
    tuple val(meta), path("megahit/intermediate_contigs/k*.local.fa"), emit: local_contigs
    tuple val(meta), path("megahit/intermediate_contigs/k*.final.contigs.fa"), emit: kfinal_contigs
    tuple val(meta), path('megahit/*.log'), emit: log
    tuple val("${task.process}"), val('megahit'), eval("megahit -v | sed 's/MEGAHIT v//'"), topic: versions, emit: versions_megahit

    script:
    def input_se = single_end ? "-r ${single_end}" : ""
    def input_pe = paired_end ? "-1 ${paired_end[0]} -2 ${paired_end[1]}" : ""

    if (input_se == "" && input_pe == "") {
        error("No paired-end or single-end files input to megahit")
    }

    // TODO: consider default kmer lengths, or calced based on read length

    """
    megahit \\
        -t ${task.cpus} \\
        ${input_se} ${input_pe} \\
        --out-prefix ${meta.id} \\
        --out-dir megahit \\
        --min-contig-len 1 \\
        --min-count 5

    ls
    """
}
