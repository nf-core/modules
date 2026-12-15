// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMSHEE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        file_schema_validator: Path?,
        samshee_args: String?
    )

    output:
    record(
        id: id,
        samplesheet: file("*_formatted.csv"),
    )

    script:
    def arg_file_schema_validator = file_schema_validator ? "--schema '{\"\$ref\": \"file:${file_schema_validator}\"}'" : ""
    def args = samshee_args ?: ""
    """
    # Run validation command and capture output
    python -m samshee ${samplesheet} \
    ${args} \
    ${arg_file_schema_validator} \
    > ${samplesheet.baseName}_formatted.csv
    """

    stub:
    """
    touch ${samplesheet.baseName}_formatted.csv
    """
}
