process METHALL_XSKEW {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7a/7a84f18fc633fff8f8e9f783d122af8848928d82f20b844235a82916b87abfe3/data'
        : 'community.wave.seqera.io/library/methall:0.1.0--36f597ea554ea3b9'}"

    input:
    tuple val(meta), val(sample), path(asm)
    tuple val(meta2), path(exclude_genes)

    output:
    tuple val(meta), path("*.xskew.tsv"), emit: tsv
    tuple val("${task.process}"), val('methall'), eval("methall --version"), topic: versions, emit: versions_methall

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def exclude_genes_arg = exclude_genes ? "--exclude-genes ${exclude_genes}" : ''
    """
    methall xskew \\
        --asm ${asm} \\
        --sample '${sample}' \\
        ${exclude_genes_arg} \\
        --output ${prefix}.xskew.tsv \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.xskew.tsv
    """
}
