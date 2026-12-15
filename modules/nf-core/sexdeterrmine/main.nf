// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEXDETERRMINE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        depth: Path,
        sample_list_file: Path?,
        sexdeterrmine_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
        tsv: file("*.tsv"),
    )

    script:
    def args = sexdeterrmine_args ?: ''
    def prefix = output_prefix ?: "${id}_sexdeterrmine"
    def sample_list = sample_list_file ? '-f ${sample_list_file}' : ''
    if ("${depth}" == "${prefix}.tsv") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    sexdeterrmine \\
        -I ${depth} \\
        ${sample_list} \\
        ${args} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: "${id}_sexdeterrmine"
    if ("${depth}" == "${prefix}.tsv") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.tsv
    touch ${prefix}.json
    """
}
