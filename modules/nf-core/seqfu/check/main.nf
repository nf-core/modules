// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQFU_CHECK {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        seqfu_check_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        check: file("${prefix}.tsv"),
    )

    script:
    def args = seqfu_check_args ?: ''
    prefix = output_prefix ?: id
    def dirFlag = reads.every { read -> read.isDirectory() } ? "--dir" : ""
    """
    seqfu \\
        check \\
        ${args} \\
        ${dirFlag} ${reads.join(' ')} > ${prefix}.tsv
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
