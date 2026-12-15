// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_ADDREPLACERG {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path?,
        read_group: String?,
        fasta: Path?,
        fai: Path?,
        gzi: Path?,
        samtools_addreplacerg_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        cram: file("${prefix}.cram", optional: true),
        sam: file("${prefix}.sam", optional: true),
        index: file("${prefix}.${file_type}.{crai,csi,bai}", optional: true),
    )

    script:
    def args = samtools_addreplacerg_args ?: ''
    def reference = fasta ? "--reference ${fasta}" : ''
    def read_group_arg = read_group ? "-r ${read_group}" : ''
    file_type = args =~ /--output-fmt\s+sam|-O\s+sam/
        ? "sam"
        : args =~ /--output-fmt\s+bam|-O\s+bam/
            ? "bam"
            : args =~ /--output-fmt\s+cram|-O\s+cram/
                ? "cram"
                : input.extension
    prefix = output_prefix ?: id
    if ("${input}" == "${prefix}.${file_type}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        addreplacerg \\
        --threads ${task.cpus - 1} \\
        ${args} \\
        ${read_group_arg} \\
        ${reference} \\
        -o ${prefix}.${file_type} \\
        ${input}
    """

    stub:
    file_type = input.extension
    prefix = output_prefix ?: id
    if ("${input}" == "${prefix}.${file_type}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.${file_type}
    """
}
