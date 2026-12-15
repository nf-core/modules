// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_FIXMATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        fasta: Path?,
        fai: Path?,
        samtools_fixmate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        cram: file("${prefix}.cram", optional: true),
        sam: file("${prefix}.sam", optional: true),
    )

    script:
    def args = samtools_fixmate_args ?: ''
    prefix = output_prefix ?: "${id}_fixmate"
    def extension = args.contains("--output-fmt sam")
        ? "sam"
        : args.contains("--output-fmt bam")
            ? "bam"
            : args.contains("--output-fmt cram")
                ? "cram"
                : "bam"
    if ("${input}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def reference_cmd = fasta ? "--reference ${fasta}" : ""
    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        fixmate  \\
        ${args} \\
        --threads ${task.cpus - 1} \\
        ${reference_cmd} \\
        ${input} \\
        ${prefix}.${extension}
    """

    stub:
    def args = samtools_fixmate_args ?: ''
    prefix = output_prefix ?: "${id}_fixmate"
    def extension = args.contains("--output-fmt sam")
        ? "sam"
        : args.contains("--output-fmt bam")
            ? "bam"
            : args.contains("--output-fmt cram")
                ? "cram"
                : "bam"
    if ("${input}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.${extension}
    """
}
