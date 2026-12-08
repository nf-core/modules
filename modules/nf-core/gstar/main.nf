process GSTAR {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/85/85ed50ac8752a4bfec13e6401ff8ff70adb3608ecf53240353b0eeec4a29ad8c/data'
        : 'community.wave.seqera.io/library/gstar:1.0--8466b559e963fc9a'}"

    input:
    tuple val(meta), path(small_rnas)
    tuple val(meta2), path(transcriptome)

    output:
    tuple val(meta), path("*.gstar.txt"), emit: alignments
    tuple val("${task.process}"), val('gstar'), eval("GSTAr.pl -v 2>&1 | sed 's/GSTAr.pl version //' || true"), topic: versions, emit: versions_gstar
    tuple val("${task.process}"), val('rnaplex'), eval("RNAplex --version | sed 's/RNAplex //'"), topic: versions, emit: versions_rnaplex

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // GSTAr writes fixed-name temp files to the working directory; one call per task
    """
    GSTAr.pl \\
        -q \\
        ${args} \\
        ${small_rnas} \\
        ${transcriptome} \\
        > ${prefix}.gstar.txt
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.gstar.txt
    """
}
