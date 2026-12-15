// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHAPEIT5_LIGATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_list: List<Path>,
        input_list_index: List<Path>,
        suffix: String?,
        shapeit5_ligate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged_variants: file("*.{vcf,bcf,vcf.gz,bcf.gz}"),
    )

    script:
    def args = shapeit5_ligate_args ?: ''
    def prefix = output_prefix ?: id
    def file_suffix = suffix ?: "vcf.gz"
    assert file_suffix in ["vcf", "vcf.gz", "bcf", "bcf.gz"]

    // Create file list using Groovy (most portable)
    def file_list = input_list
        .collect { file_path -> "${file_path}" }
        .toSorted()
        .join('\n')

    """
    echo "${file_list}" > all_files.txt

    SHAPEIT5_ligate \\
        ${args} \\
        --input all_files.txt \\
        --thread ${task.cpus} \\
        --output ${prefix}.${file_suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    def file_suffix = suffix ?: "vcf.gz"
    assert file_suffix in ["vcf", "vcf.gz", "bcf", "bcf.gz"]
    def create_cmd = file_suffix.endsWith(".gz") ? 'echo "" | gzip >' : "touch"
    """
    ${create_cmd} ${prefix}.${file_suffix}
    """
}
