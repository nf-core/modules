// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ENTREZDIRECT_ESEARCH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        term: String,
        database: String,
        entrezdirect_esearch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        xml: file("*.xml"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = entrezdirect_esearch_args ?: ''
    """
    esearch \\
        -db ${database} \\
        -query ${term} \\
        ${args} > ${prefix}.xml

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.xml

    """
}
