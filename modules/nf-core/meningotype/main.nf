// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MENINGOTYPE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c0/c07990a163ac46fcb98851087585e3f43c359e0331867809a87e4592d106524b/data'
        : 'community.wave.seqera.io/library/meningotype_biopython_python_setuptools:621a9ce3ad73b552'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val("meningotype"), eval("meningotype --version 2>&1 | sed 's/^.*meningotype v//'"), emit: versions_meningotype, topic: versions
    tuple val("${task.process}"), val("biopython"), eval("python -c 'import Bio; print(Bio.__version__)'"), emit: versions_biopython, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    meningotype \\
        ${args} \\
        ${fasta} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tsv
    """
}
