// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVPYTOR_HISTOGRAM {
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
    def bins = bin_sizes ?: '1000'
    """
    cnvpytor \\
        -root ${pytor} \\
        -his ${bins}
    """

    stub:
    """
    touch ${pytor.baseName}.pytor
    """
}
