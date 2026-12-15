// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_AMPLICONCLIP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bed: Path,
        save_cliprejects: Boolean,
        save_clipstats: Boolean,
        samtools_ampliconclip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.clipallowed.bam"),
        stats: file("*.clipstats.txt", optional: true),
        rejects_bam: file("*.cliprejects.bam", optional: true),
    )

    script:
    def args = samtools_ampliconclip_args ?: ''
    def prefix = output_prefix ?: id
    def rejects = save_cliprejects ? "--rejects-file ${prefix}.cliprejects.bam" : ""
    def stats = save_clipstats ? "-f ${prefix}.clipstats.txt" : ""
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        ampliconclip \\
        --threads ${task.cpus - 1} \\
        ${args} \\
        ${rejects} \\
        ${stats} \\
        -b ${bed} \\
        -o ${prefix}.clipallowed.bam \\
        ${bam}
    """

    stub:

    def prefix = output_prefix ?: id
    def rejects = save_cliprejects ? "touch ${prefix}.cliprejects.bam" : ""
    def stats = save_clipstats ? "touch ${prefix}.clipstats.txt" : ""

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.clipallowed.bam
    ${rejects}
    ${stats}
    """
}
