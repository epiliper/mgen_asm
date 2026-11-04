process BAKTA_BAKTA {
    tag "${meta.id}"
    // label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // Pinned to bakta 1.11.4 + amrfinder 4.0.23 (quay.io/biocontainers), rather than the upstream
    // nf-core module's bakta 1.12.0 + amrfinder 4.2.7 wave image, because amrfinder 4.2.7 requires
    // an AMRFinderPlus database >= 2025-09-22.2 and our bakta_db's amrfinderplus-db is 2024-12-18.1.
    // See bakta-bakta.diff for details.
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bakta:1.11.4--pyhdfd78af_0'
        : 'quay.io/biocontainers/bakta:1.11.4--pyhdfd78af_0'}"

    input:
    tuple val(meta), path(fasta)
    val genus
    val species
    val db
    val suffix

    output:
    // path proteins
    // path prodigal_tf
    // path regions
    // path hmms
    tuple val(meta), path("${prefix}.embl"), emit: embl
    tuple val(meta), path("${prefix}.faa"), emit: faa
    tuple val(meta), path("${prefix}.ffn"), emit: ffn
    tuple val(meta), path("${prefix}.fna"), emit: fna
    tuple val(meta), path("${prefix}.gbff"), emit: gbff
    tuple val(meta), path("${prefix}.gff3"), emit: gff
    tuple val(meta), path("${prefix}.hypotheticals.tsv"), emit: hypotheticals_tsv
    tuple val(meta), path("${prefix}.hypotheticals.faa"), emit: hypotheticals_faa
    tuple val(meta), path("${prefix}.tsv"), emit: tsv
    tuple val(meta), path("${prefix}.txt"), emit: txt
    tuple val(meta), path("${prefix}.json"), emit: json
    tuple val(meta), path("${prefix}.log"), emit: log
    tuple val("${task.process}"), val('bakta'), eval("bakta --version 2>&1 | sed 's/.*bakta //'"), emit: versions_bakta, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = "${task.ext.prefix}_${suffix}" ?: "${meta.id}_${suffix}"
    // def proteins_opt = proteins ? "--proteins ${proteins[0]}" : ""
    // def prodigal_tf_opt = prodigal_tf ? "--prodigal-tf ${prodigal_tf[0]}" : ""
    // def regions_opt = regions ? "--regions ${regions}" : ""
    // def hmms_opt = hmms ? "--hmms ${hmms}" : ""

    // ${proteins_opt} \\
    // ${prodigal_tf_opt} \\
    // ${regions_opt} \\
    // ${hmms_opt} \\

    """
    ## Fake home due to fontconfig 'no writeable cache directory' issue
    mkdir nxf_home
    export HOME=\$PWD/nxf_home

    set +e
    bakta \\
        ${fasta} \\
        ${args} \\
        --threads ${task.cpus} \\
        --prefix ${prefix} \\
        --genus ${genus} \\
        --species ${species} \\
        --db ${db}
    bakta_exit=\$?
    set -e

    ## Bakta buries real failure causes (e.g. amrfinder exit codes) in its own log file
    ## rather than stdout/stderr, so surface it here for visibility in Nextflow's error report.
    if [ "\${bakta_exit}" -ne 0 ]; then
        echo "---- ${prefix}.log (bakta exited \${bakta_exit}) ----" >&2
        cat "${prefix}.log" >&2 || true
        exit "\${bakta_exit}"
    fi
    """

    stub:
    prefix = "${task.ext.prefix}_${suffix}" ?: "${meta.id}_${suffix}"
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    export FONTCONFIG_PATH=\$PWD/.fontconfig
    export XDG_CACHE_HOME=\$PWD/.cache
    mkdir .fontconfig .cache
    mkdir nxf_home
    export HOME=\$PWD/nxf_home

    touch ${prefix}.embl
    touch ${prefix}.faa
    touch ${prefix}.ffn
    touch ${prefix}.fna
    touch ${prefix}.gbff
    touch ${prefix}.gff3
    touch ${prefix}.hypotheticals.tsv
    touch ${prefix}.hypotheticals.faa
    touch ${prefix}.tsv
    touch ${prefix}.txt
    touch ${prefix}.json
    touch ${prefix}.log
    """
}
