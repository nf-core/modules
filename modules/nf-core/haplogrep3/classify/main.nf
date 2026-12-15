// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAPLOGREP3_CLASSIFY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        inputfile: Path,
        haplogrep3_classify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = haplogrep3_classify_args ?: ''
    def prefix = output_prefix ?: id
    """
    haplogrep3 \\
        classify \\
        ${args} \\
        --in ${inputfile} \\
        --out ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
