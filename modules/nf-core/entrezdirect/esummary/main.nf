// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ENTREZDIRECT_ESUMMARY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        uids_file: Path?,
        uid: String?,
        database: String,
        entrezdirect_esummary_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        xml: file("*.xml"),
    )

    script:
    def args = entrezdirect_esummary_args ?: ''
    def prefix = output_prefix ?: id
    def input_arg = uids_file ? "-input ${uids_file}" : "-id ${uid}"
    if (!uid && !uids_file) {
        error("No input. Valid input: an identifier or a .txt file with identifiers")
    }
    if (uid && uids_file) {
        error("Only one input is required: a single identifier or a .txt file with identifiers")
    }
    """
    esummary \\
        ${args} \\
        -db ${database} \\
        ${input_arg} > ${prefix}.xml

    """

    stub:
    def prefix = output_prefix ?: id
    if (!uid && !uids_file) {
        error("No input. Valid input: an identifier or a .txt file with identifiers")
    }
    if (uid && uids_file) {
        error("Only one input is required: a single identifier or a .txt file with identifiers")
    }
    """
    touch ${prefix}.xml

    """
}
