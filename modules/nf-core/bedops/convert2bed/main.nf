// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDOPS_CONVERT2BED {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        in_file: Path,
        convert2bed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = convert2bed_args ?: ''
    def prefix = output_prefix ?: id
    def format = in_file.extension
    """
    convert2bed \\
        ${args} \\
        -i ${format} \\
        < ${in_file} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
