// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_ESLALIPID {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        aln: Path,
        hmmer_eslalipid_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pid: file("${prefix}.alipid.txt"),
    )

    script:
    prefix = output_prefix ?: id
    """
    esl-alipid \\
        ${hmmer_eslalipid_args ?: ''} \\
        ${aln} \\
        > ${prefix}.alipid.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.alipid.txt
    """
}
