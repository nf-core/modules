// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE_SAMPLE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        extension: String?,
        glimpse_sample_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        haplo_sampled: file("*.{vcf,bcf,vcf.gz,bcf.gz}"),
    )

    script:
    def args = glimpse_sample_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = extension ?: "vcf.gz"

    """
    GLIMPSE_sample \\
        ${args} \\
        --input ${input} \\
        --thread ${task.cpus} \\
        --output ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = extension ?: "vcf.gz"

    def create_cmd = suffix.endsWith(".gz") ? "echo | gzip >" : "touch"

    """
    ${create_cmd} ${prefix}.${suffix}
    """
}
