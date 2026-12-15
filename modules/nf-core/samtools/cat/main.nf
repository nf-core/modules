// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_CAT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_files: List<Path>,
        samtools_cat_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs input_files, '?/*'

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        cram: file("${prefix}.cram", optional: true),
    )

    script:
    def args = samtools_cat_args ?: ''
    prefix = output_prefix ?: id
    def file_type = input_files[0].extension
    """
    samtools \\
        cat \\
        ${args} \\
        -o ${prefix}.${file_type} \\
        ${input_files.join(' ')}
    """

    stub:
    prefix = output_prefix ?: id
    def file_type = input_files[0].extension
    """
    touch ${prefix}.${file_type}
    """
}
