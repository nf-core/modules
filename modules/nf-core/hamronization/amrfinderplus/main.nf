// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAMRONIZATION_AMRFINDERPLUS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        report: Path,
        format: String,
        software_version: String,
        reference_db_version: String,
        hamronization_amrfinderplus_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json", optional: true),
        tsv: file("*.tsv", optional: true),
    )

    script:
    def args = hamronization_amrfinderplus_args ?: ''
    def prefix = output_prefix ?: id
    """
    hamronize \\
        amrfinderplus \\
        ${report} \\
        ${args} \\
        --format ${format} \\
        --analysis_software_version ${software_version} \\
        --reference_database_version ${reference_db_version} \\
        --input_file_name ${prefix} \\
        > ${prefix}.${format}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.${format}
    """
}
