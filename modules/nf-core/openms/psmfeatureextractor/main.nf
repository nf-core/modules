// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_PSMFEATUREEXTRACTOR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        id_file: Path,
        openms_psmfeatureextractor_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        idxml: file("${prefix}.idXML"),
    )

    script:
    def args = openms_psmfeatureextractor_args ?: ''
    prefix = output_prefix ?: id
    if ("${id_file}" == "${prefix}.idXML") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    PSMFeatureExtractor \\
        -in ${id_file} \\
        -out ${prefix}.idXML \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    if ("${id_file}" == "${prefix}.idXML") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.idXML
    """
}
