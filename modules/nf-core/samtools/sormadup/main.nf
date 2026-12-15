// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_SORMADUP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        fasta: Path?,
        fai: Path?,
        samtools_cat_args: String?,
        samtools_collate_args: String?,
        samtools_fixmate_args: String?,
        samtools_sort_args: String?,
        samtools_markdup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        cram: file("*.cram", optional: true),
        csi: file("*.csi", optional: true),
        crai: file("*.crai", optional: true),
        metrics: file("*.metrics"),
    )

    script:
    def args = samtools_cat_args ?: ''
    def args2 = samtools_collate_args ?: ''
    def args3 = samtools_fixmate_args ?: ''
    def args4 = samtools_sort_args ?: ''
    def args5 = samtools_markdup_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args5.contains("--output-fmt sam")
        ? "sam"
        : args5.contains("--output-fmt cram")
            ? "cram"
            : "bam"
    def reference = fasta ? "--reference ${fasta}" : ""

    """
    samtools cat \\
        ${args} \\
        ${input.join(' ')}  \\
    | \\
    samtools collate \\
        ${args2} \\
        -O \\
        -u \\
        -T ${prefix}.collate \\
        --threads ${task.cpus} \\
        ${reference} \\
        - \\
    | \\
    samtools fixmate \\
        ${args3} \\
        -m \\
        -u \\
        --threads ${task.cpus} \\
        - \\
        - \\
    | \\
    samtools sort \\
        ${args4} \\
        -u \\
        -T ${prefix}.sort \\
        --threads ${task.cpus} \\
        - \\
    | \\
    samtools markdup \\
        -T ${prefix} \\
        -f ${prefix}.metrics \\
        --threads ${task.cpus} \\
        ${reference} \\
        ${args5} \\
        - \\
        ${prefix}.${extension}

    """

    stub:
    def args5 = samtools_markdup_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args5.contains("--output-fmt sam")
        ? "sam"
        : args5.contains("--output-fmt cram")
            ? "cram"
            : "bam"

    """
    touch ${prefix}.${extension}
    touch ${prefix}.metrics
    """
}
