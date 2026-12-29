process METHALL_REGIONS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7a/7a84f18fc633fff8f8e9f783d122af8848928d82f20b844235a82916b87abfe3/data'
        : 'community.wave.seqera.io/library/methall:0.1.0--36f597ea554ea3b9'}"

    input:
    tuple val(meta), path(regions)
    val(format)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv, optional: true
    tuple val(meta), path("*.bed"), emit: bed, optional: true
    tuple val("${task.process}"), val('methall'), eval("methall --version"), topic: versions, emit: versions_methall

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def extension = format == 'bed' ? 'bed' : 'tsv'
    if ("${regions}" == "${prefix}.${extension}") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    methall regions \\
        --regions ${regions} \\
        --format ${format} \\
        --output ${prefix}.${extension} \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def extension = format == 'bed' ? 'bed' : 'tsv'
    if ("${regions}" == "${prefix}.${extension}") error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    touch ${prefix}.${extension}
    """
}
