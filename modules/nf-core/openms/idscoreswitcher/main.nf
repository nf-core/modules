// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_IDSCORESWITCHER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        idxml: Path,
        openms_idscoreswitcher_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        idxml: file("*.idXML"),
    )

    script:
    def args = openms_idscoreswitcher_args ?: ''
    def prefix = output_prefix ?: id
    if ("${idxml}" == "${prefix}.idXML") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    IDScoreSwitcher \\
        -in ${idxml} \\
        -out ${prefix}.idXML \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${idxml}" == "${prefix}.idXML") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.idXML
    """
}
