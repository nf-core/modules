// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FFQ {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ids: List<String>,
        ffq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json"),
    )

    script:
    def id_list = ids.toSorted()
    def name = id_list.size() == 1 ? ids[0] : 'metadata'
    def prefix = output_prefix ?: "${name}"
    """
    ffq \\
        ${id_list.join(' ')} \\
        ${ffq_args ?: ''} \\
        > ${prefix}.json
    """

    stub:
    def id_list = ids.toSorted()
    def name = id_list.size() == 1 ? ids[0] : 'metadata'
    def prefix = output_prefix ?: "${name}"
    """
    touch ${prefix}.json
    """
}
