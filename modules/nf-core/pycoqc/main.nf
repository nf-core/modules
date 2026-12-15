// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYCOQC {
    tag "${summary}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        summary: Path,
        pycoqc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*.html"),
        json: file("*.json"),
    )

    script:
    def args = pycoqc_args ?: ''
    def prefix = output_prefix ?: id
    """
    pycoQC \\
        ${args} \\
        -f ${summary} \\
        -o ${prefix}.html \\
        -j ${prefix}.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.html
    touch ${prefix}.json
    """
}
