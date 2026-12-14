process MAXCOMBAT {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
?         'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d4/d4e6c2e71e8f574acc948f55b07eec4b35e3d2d6580a766dd23f33470dac6379/data'
:         'community.wave.seqera.io/library/python_maxcombat:87ec083a135d0f4d' }"

    input:
    tuple val(meta), path(count_file, stageAs: "?/*"), path(design_file)
    path maxcombat_config

    output:
    tuple val(meta), path("*.corrected.*"), emit: counts
    tuple val("${task.process}"), val('maxcombat'), eval("maxcombat --version 2>&1 | sed 's/maxcombat //g'"), topic: versions, emit: versions_maxcombat

    when:
    task.ext.when == null || task.ext.when


    script:
    def args      = task.ext.args   ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def extension = count_file.name.endsWith('.gz') ? "${count_file.baseName.tokenize('.').last()}.gz" : count_file.extension
    """
    maxcombat \\
        --counts $count_file \\
        --design $design_file \\
        ${maxcombat_config ? "--config ${maxcombat_config}" : ''} \\
        --cpus ${task.cpus} \\
        --out ${prefix}.corrected.${extension} \\
        $args
    """

    stub:
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def extension = count_file.name.endsWith('.gz') ? "${count_file.baseName.tokenize('.').last()}.gz" : count_file.extension
    """
    ${extension.endsWith('.gz') ? "echo '' | gzip >" : 'touch'} ${prefix}.corrected.${extension}
    """
}
