process PCANGSD_PCA {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/6e/6eb667c523599f2ff47ff2b1977b30bb4255297e8239775e2238c16fb8ca158c/data'
        : 'community.wave.seqera.io/library/pcangsd:1.37.0--3535af19c195646e'}"

    input:
    tuple val(meta), path(beagle_file)

    output:
    tuple val(meta), path("*.cov"), emit: covariance
    tuple val(meta), path("*.log"), emit: log
    tuple val("${task.process}"), val('pcangsd'), eval("pcangsd --version"), topic: versions, emit: versions_pcangsd

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    pcangsd \\
        --threads ${task.cpus} \\
        --beagle ${beagle_file} \\
        --out ${prefix} \\
        $args
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo $args

    touch ${prefix}.cov
    touch ${prefix}.log
    """
}
