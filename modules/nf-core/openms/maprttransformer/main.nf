// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_MAPRTTRANSFORMER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        in_file: Path,
        trafoxml: Path,
        openms_maprttransformer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aligned: file("${prefix}.${in_file.extension}"),
    )

    script:
    def args = openms_maprttransformer_args ?: ''
    prefix = output_prefix ?: "${id}_aligned"
    if ("${in_file}" == "${prefix}.${in_file.extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    MapRTTransformer \\
        -in ${in_file} \\
        -trafo_in ${trafoxml} \\
        -out ${prefix}.${in_file.extension} \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_aligned"
    if ("${in_file}" == "${prefix}.${in_file.extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.${in_file.extension}
    """
}
