// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EMBOSS_SEQRET {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequence: Path,
        out_ext: String,
        emboss_seqret_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        outseq: file("*.${out_ext}"),
    )

    script:
    def args = emboss_seqret_args ?: ''
    def prefix = output_prefix ?: id
    def osformat = args.contains('-osformat') ? '' : "-osformat ${out_ext}"
    """
    seqret \\
        ${args} \\
        -sequence ${sequence} \\
        ${osformat} \\
        -outseq ${prefix}.${out_ext}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.${out_ext}
    """
}
