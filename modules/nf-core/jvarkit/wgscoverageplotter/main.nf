// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process JVARKIT_WGSCOVERAGEPLOTTER {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c9/c9e4b0ad19da54bf4de75b95e0ab197686721c2e7cfeeeb489121cdf154d929c/data'
        : 'community.wave.seqera.io/library/jvarkit:2024.08.25--46cbc393296af123'}"

    input:
    tuple val(meta),  path(bam), path(bai)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fai)
    tuple val(meta4), path(dict)
    output:
    tuple val(meta),  path("*.svg"), emit: output
    tuple val("${task.process}"), val('jvarkit'), eval("jvarkit -v"), emit: versions_jvarkit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args        = task.ext.args ?: ''
    def prefix       = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p TMP

    jvarkit -Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP wgscoverageplotter \\
        -R ${fasta} \\
        ${args} \\
        ${bam} > "${prefix}.svg"

    rm -rf TMP
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch "${prefix}.svg"
    """
}
