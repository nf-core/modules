// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVPYTOR_IMPORTREADDEPTH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_file: Path,
        index: Path,
        fasta: Path?,
        fai: Path?,
        cnvpytor_importreaddepth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pytor: file("*.pytor"),
    )

    script:
    def args = cnvpytor_importreaddepth_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "-T ${fasta}" : ''
    """
    cnvpytor \\
        -root ${prefix}.pytor \\
        -rd ${input_file} \\
        ${args} \\
        ${reference}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pytor
    """
}
