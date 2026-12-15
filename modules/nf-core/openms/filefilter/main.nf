// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_FILEFILTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        file: Path,
        openms_filefilter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mzml: file("*.mzML", optional: true),
        featurexml: file("*.featureXML", optional: true),
        consensusxml: file("*.consensusXML", optional: true),
    )

    script:
    def args = openms_filefilter_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = file.extension
    if ("${file}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    FileFilter \\
        -in ${file} \\
        -out ${prefix}.${suffix} \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = file.extension
    if ("${file}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.${suffix}
    """
}
