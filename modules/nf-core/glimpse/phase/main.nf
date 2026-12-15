// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE_PHASE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        samples_file: Path?,
        reference: Path,
        reference_index: Path,
        map: Path?,
        input_region: String,
        output_region: String,
        extension: String?,
        glimpse_phase_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        phased_variants: file("*.{vcf,bcf,vcf.gz,bcf.gz}"),
    )

    script:
    def args = glimpse_phase_args ?: ''
    def prefix = output_prefix ?: "${id}_${input_region.replace(":", "_")}"
    def suffix = extension ?: "vcf.gz"

    def map_command = map ? "--map ${map}" : ""
    def samples_file_command = samples_file ? "--samples-file ${samples_file}" : ""

    """
    GLIMPSE_phase \\
        ${args} \\
        --input ${input} \\
        --reference ${reference} \\
        ${map_command} \\
        ${samples_file_command} \\
        --input-region ${input_region} \\
        --output-region ${output_region} \\
        --thread ${task.cpus} \\
        --output ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: "${id}_${input_region.replace(":", "_")}"
    def suffix = extension ?: "vcf.gz"

    def create_cmd = suffix.endsWith(".gz") ? "echo | gzip >" : "touch"

    """
    ${create_cmd} ${prefix}.${suffix}
    """
}
