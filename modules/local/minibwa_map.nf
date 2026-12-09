process MINIBWA_MAP {
    tag "${meta.id}"
    label "process_high"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ec/ecd6faa7d0bc3c9a6f49bb0ace74108375850ae8ba4ae6c5fbcc1679f756b374/data'
        : 'community.wave.seqera.io/library/minibwa_samtools_htslib:6f37dc94f6ac9e37'}"

    input:
    tuple val(meta), val(suffix), path(paired_end), path(single_end), path(index)

    output:
    tuple val(meta), val(suffix), path("*${meta.id}*.bam"), emit: bam
    tuple val(meta), val(suffix), path("${meta.id}*.bai"), emit: bai

    script:
    def map_cmd = "minibwa map \$INDEX --eqx -t ${task.cpus} -k 14 -c 2000 -m 20"
    def view = "samtools view -hb -F 2308 -@ ${task.cpus}"

    def map_paired = paired_end ? "${map_cmd} ${paired_end} | ${view} > ${meta.id}_paired.bam" : ""
    def map_single = single_end ? "${map_cmd} ${single_end} | ${view} > ${meta.id}_single.bam" : ""

    def merge = paired_end && single_end
        ? """
        samtools merge -@ ${task.cpus} ${meta.id}_${suffix}.bam ${meta.id}_paired.bam ${meta.id}_single.bam &&\\
            rm ${meta.id}_single.bam ${meta.id}_paired.bam
        """
        : paired_end ? "mv ${meta.id}_paired.bam ${meta.id}_${suffix}.bam" : "mv ${meta.id}_single.bam ${meta.id}_${suffix}.bam"

    """
    ls 
    ls minibwa/
    INDEX=`find -L ./ -name "*.l2b" | sed 's/\\.l2b\$//'`
    ${map_paired}
    ${map_single}
    ${merge}
    samtools sort -@ ${task.cpus} ${meta.id}_${suffix}.bam -o sorted
    mv sorted ${meta.id}_${suffix}.bam
    samtools index -@ ${task.cpus} ${meta.id}_${suffix}.bam
    """
}
