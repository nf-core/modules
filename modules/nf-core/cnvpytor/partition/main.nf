// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVPYTOR_PARTITION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pytor: Path,
        bin_sizes: String?,
        cnvpytor_partition_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pytor: file("${prefix}.pytor"),
    )

    script:
    def bins = bin_sizes ?: '1000'
    def args = cnvpytor_partition_args ?: ''
    prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=\$(pwd)/.mplconfig

    cnvpytor \\
        -root ${pytor} \\
        -partition ${bins} \\
        ${args}

    cp ${pytor} ${prefix}.pytor
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.pytor
    """
}
