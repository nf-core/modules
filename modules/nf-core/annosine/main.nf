// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ANNOSINE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/53/53fafb41908025ecf71a804a1ae7a6554329747c951134e6488c7cfc03c33853/data'
        : 'community.wave.seqera.io/library/annosine2:2.0.9--bde69ea3c18b47e0'}"

    input:
    tuple val(meta), path(fasta)
    val mode

    output:
    tuple val(meta), path("${prefix}.log"), emit: log
    tuple val(meta), path("${prefix}.fa") , emit: fa, optional: true
    tuple val("${task.process}"), val('annosine'), eval("python -c 'import importlib.metadata as m; print(m.version(\"annosine2\"))'"), emit: versions_annosine, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args   ?: ''
    prefix      = task.ext.prefix ?: "${meta.id}_annosine"
    if ( "${fasta}" == "${prefix}.fa" ) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    AnnoSINE_v2 \\
        ${args} \\
        --threads ${task.cpus} \\
        ${mode} \\
        ${fasta} \\
        ${prefix} \\
        &> >(tee ${prefix}.log 2>&1)

    mv \\
        ${prefix}/Seed_SINE.fa \\
        ${prefix}.fa \\
        || echo 'AnnoSINE_v2 did not find SINE sequences. See log for details!'
    """

    stub:
    prefix      = task.ext.prefix ?: "${meta.id}_annosine"
    if ( "${fasta}" == "${prefix}.fa" ) error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    """
    touch ${prefix}.log
    touch ${prefix}.fa
    """
}
