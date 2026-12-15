// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_IMPORT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        samtools_import_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sam: file("*.sam", optional: true),
        bam: file("*.bam", optional: true),
        cram: file("*.cram", optional: true),
    )

    script:
    def args = samtools_import_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("--output-fmt sam")
        ? "sam"
        : args.contains("--output-fmt bam")
            ? "bam"
            : args.contains("--output-fmt cram")
                ? "cram"
                : "bam"
    def input = reads.size() > 1 && single_end
        ? reads.join(" -0")
        : reads.size() > 1 && !single_end
            ? "-1 ${reads[0]} -2 ${reads[1]}"
            : single_end
                ? "-0 ${reads[0]}"
                : !single_end
                    ? "-s ${reads[0]}"
                    : reads.join(' ')
    // if all else fails, just add the reads without flags
    """
    samtools \\
        import \\
        ${input} \\
        ${args} \\
        -@ ${task.cpus} \\
        -o ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.bam
    """
}
