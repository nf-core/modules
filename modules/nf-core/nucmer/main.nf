// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process NUCMER {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/04/04f68c38c0113f40d5f19e840243e6b3dc20116c3a0399882b5136ac28ef7182/data'
        : 'community.wave.seqera.io/library/mummer:3.23--615855d216a8c6fc'}"

    input:
    tuple val(meta), path(ref), path(query)

    output:
    tuple val(meta), path("*.delta") , emit: delta
    tuple val(meta), path("*.coords"), emit: coords
    tuple val("${task.process}"), val('nucmer'), eval("nucmer --version 2>&1  | sed -n 's/NUCmer (NUCleotide MUMmer) version //p'"), topic: versions, emit: versions_nucmer

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def is_compressed_ref   = ref.getName().endsWith(".gz")   ? true : false
    def is_compressed_query = query.getName().endsWith(".gz") ? true : false
    def fasta_name_ref      = ref.getName().replace(".gz", "")
    def fasta_name_query    = query.getName().replace(".gz", "")
    """
    if [ "${is_compressed_ref}" == "true" ]; then
        gzip -c -d ${ref} > ${fasta_name_ref}
    fi
    if [ "${is_compressed_query}" == "true" ]; then
        gzip -c -d ${query} > ${fasta_name_query}
    fi

    nucmer \\
        -p ${prefix} \\
        --coords \\
        ${args} \\
        ${fasta_name_ref} \\
        ${fasta_name_query}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.delta
    touch ${prefix}.coords
    """
}
