// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAPLOGREP2_CLASSIFY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        inputfile: Path,
        format: String,
        haplogrep2_classify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = haplogrep2_classify_args ?: ''
    def prefix = output_prefix ?: id
    """
    haplogrep \\
        classify \\
        ${args} \\
        --in ${inputfile} \\
        --out ${prefix}.txt \\
        --format ${format}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
