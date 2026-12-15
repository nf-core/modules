// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLUSTY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        distances: Path,
        objects: Path?,
        clusty_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        assignments: file("*.tsv"),
    )

    script:
    def args = clusty_args ?: ''
    def prefix = output_prefix ?: id
    def objects_arg = objects ? "--objects-file ${objects}" : ""

    if ("${distances}" == "${prefix}.tsv") {

        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    clusty \\
        ${args} \\
        -t ${task.cpus} \\
        ${objects_arg} \\
        ${distances} \\
        ${prefix}.tsv
    """

    stub:
    def args = clusty_args ?: ''
    def prefix = output_prefix ?: id
    def objects_arg = objects ? "--objects-file ${objects}" : ""

    if ("${distances}" == "${prefix}.tsv") {

        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    echo ${args}
    echo ${objects_arg}
    touch ${prefix}.tsv
    """
}
