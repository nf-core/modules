// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVPYTOR_CALLCNVS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pytor: Path,
        bin_sizes: String?
    )

    output:
    record(
        id: id,
        pytor: file("${pytor.baseName}.pytor"),
    )

    script:
    def bins_cmd = bin_sizes ? "-call ${bin_sizes}" : '-call 1000'
    """
    cnvpytor \\
        -root ${pytor} \\
        ${bins_cmd}
    """

    stub:
    """
    touch ${pytor.baseName}.pytor
    """
}
