// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FMHFUNPROFILER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        ko_sketch: Path,
        ksize: String,
        scaled: String,
        fmhfunprofiler_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        csv: file("*.csv"),
    )

    script:
    def args = fmhfunprofiler_args ?: ''
    def prefix = output_prefix ?: id
    """
    funcprofiler \\
        ${args} \\
        ${reads} \\
        ${ko_sketch} \\
        ${ksize} \\
        ${scaled} \\
        ${prefix}.csv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.csv
    """
}
