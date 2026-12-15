// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_IDFILTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        id_file: Path,
        filter_file: Path?,
        openms_idfilter_args: String?,
        openms_idfilter_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        filtered: file("*.{idXML,consensusXML}"),
    )

    script:
    def args = openms_idfilter_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = id_file.extension
    if ("${id_file}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    // Optional filtering via filter_file
    def filter_citerion = openms_idfilter_args2 ?: "-whitelist:peptides"
    def filter = filter_file ? "${filter_citerion} ${filter_file}" : ""

    """
    IDFilter -in ${id_file} \\
        -out ${prefix}.${suffix} \\
        -threads ${task.cpus} \\
        ${filter} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = id_file.extension
    if ("${id_file}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.${suffix}
    """
}
