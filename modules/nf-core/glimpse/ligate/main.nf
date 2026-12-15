// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE_LIGATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_list: List<Path>,
        input_index: Set<Path>,
        extension: String?,
        glimpse_ligate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged_variants: file("*.{vcf,bcf,vcf.gz,bcf.gz}"),
    )

    script:
    def args = glimpse_ligate_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = extension ?: "vcf.gz"

    // Create file list using Groovy (most portable)
    def file_list = input_list
        .collect { file_path -> "${file_path}" }
        .toSorted()
        .join('\n')

    """
    echo "${file_list}" > all_files.txt

    GLIMPSE_ligate \\
        ${args} \\
        --input all_files.txt \\
        --thread ${task.cpus} \\
        --output ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = extension ?: "vcf.gz"

    def create_cmd = suffix.endsWith(".gz") ? "echo '' | gzip >" : "touch"

    """
    ${create_cmd} ${prefix}.${suffix}
    """
}
