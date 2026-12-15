// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MTNUCRATIO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        mt_id: String,
        mtnucratio_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mtnucratio: file("*.mtnucratio"),
        json: file("*.json"),
    )

    script:
    def args = mtnucratio_args ?: ''
    """
    mtnucratio \\
        ${args} \\
        ${bam} \\
        ${mt_id}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.mtnucratio
    touch ${prefix}.json
    """
}
