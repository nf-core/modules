// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAXPASTA_STANDARDISE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        profile: Path,
        taxonomy: Path?,
        profiler: String,
        format: String,
        taxpasta_standardise_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        standardised_profile: file("*.{tsv,csv,arrow,parquet,biom}"),
    )

    script:
    def args = taxpasta_standardise_args ?: ''
    def prefix = output_prefix ?: id
    def taxonomy_option = taxonomy ? "--taxonomy ${taxonomy}" : ''
    """
    taxpasta standardise \\
        --profiler ${profiler} \\
        --output ${prefix}.${format} \\
        ${args} \\
        ${taxonomy_option} \\
        ${profile}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.${format}
    """
}
