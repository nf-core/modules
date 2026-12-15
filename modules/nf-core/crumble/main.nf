// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CRUMBLE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        keepbed: Path?,
        bedout: Boolean?,
        crumble_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        cram: file("*.cram", optional: true),
        sam: file("*.sam", optional: true),
        bed: file("*.bed", optional: true),
    )

    script:
    def args = crumble_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("-O sam")
        ? "sam"
        : args.contains("-O bam")
            ? "bam"
            : args.contains("-O cram")
                ? "cram"
                : "bam"
    def bedin = keepbed ? "-R ${keepbed}" : ""
    def bedout_args = bedout ? "-b ${prefix}.out.bed" : ""
    if ("${input}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    crumble \\
        ${args} \\
        ${bedin} \\
        ${bedout_args} \\
        ${input} \\
        ${prefix}.${extension}
    """

    stub:
    def args = crumble_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("-O sam")
        ? "sam"
        : args.contains("-O bam")
            ? "bam"
            : args.contains("-O cram")
                ? "cram"
                : "bam"
    def bedout_args = bedout ? "touch ${prefix}.out.bed" : ''
    if ("${input}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.${extension}
    ${bedout_args}
    """
}
