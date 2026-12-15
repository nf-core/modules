// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAXPASTA_MERGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        profiles: List<Path>,
        taxonomy: Path?,
        samplesheet: Path?,
        profiler: String,
        format: String,
        taxpasta_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged_profiles: file("*.{tsv,csv,arrow,parquet,biom}"),
    )

    script:
    def args = taxpasta_merge_args ?: ''
    def prefix = output_prefix ?: id
    def taxonomy_option = taxonomy ? "--taxonomy ${taxonomy}" : ''
    def samplesheet_input = samplesheet ? "-s ${samplesheet}" : ''
    """
    taxpasta merge \\
        --profiler ${profiler} \\
        --output ${prefix}.${format} \\
        ${args} \\
        ${taxonomy_option} \\
        ${samplesheet_input} \\
        ${profiles.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.${format}
    """
}
