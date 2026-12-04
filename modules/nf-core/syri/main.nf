// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SYRI {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/bd/bdce10364c28c39caa1b62061d9c4fc30164e8146b7b68d305e7cc6a509db06c/data'
        : 'community.wave.seqera.io/library/syri_pandas:d93ff587346f3862'}"

    input:
    tuple val(meta), path(infile)
    tuple val(meta2), path(query_fasta)
    tuple val(meta3), path(reference_fasta)
    val(file_type)

    output:
    tuple val(meta), path("*.syri.out"), emit: syri , optional: true
    tuple val(meta), path("*.error.log"), emit: error , optional: true
    tuple val("${task.process}"), val('syri'), eval("syri --version"), emit: versions_syri, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ( ! ( file_type in [ 'T', 'S', 'B', 'P' ] ) ) { error "File type should be one of [ 'T', 'S', 'B', 'P' ]" }
    """
    syri \\
        -c ${infile} \\
        -q ${query_fasta} \\
        -r ${reference_fasta} \\
        -F ${file_type} \\
        ${args} \\
        --prefix ${prefix} \\
        2>| >(tee "${prefix}.error.log" >&2) \\
        || echo "Errors from syri printed to ${prefix}.error.log"

    [ -f "${prefix}.syri.out" ] \\
        && rm "${prefix}.error.log" \\
        || echo 'Syri failed and no syri.out file was created'
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.syri.out
    """
}
