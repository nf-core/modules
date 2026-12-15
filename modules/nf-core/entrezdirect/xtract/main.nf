// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ENTREZDIRECT_XTRACT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        xml_input: Path,
        pattern: String,
        element: String,
        sep: String,
        entrezdirect_xtract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = entrezdirect_xtract_args ?: ''
    def prefix = output_prefix ?: id
    """
    cat ${xml_input} | xtract \\
        -pattern ${pattern} \\
        -tab ${sep} \\
        -element ${element} \\
        ${args} \\
        > ${prefix}.txt

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.txt

    """
}
