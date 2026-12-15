// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIOBAMBAM_BAMSORMADUP {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        fasta: Path?,
        fai: Path?,
        biobambam_bamsormadup_args: String?,
        biobambam_bamsormadup_args2: String?,
        output_prefix: String?
    )

    stage:
    stageAs bams, "?/*"

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        bam_index: file("*.bam.bai", optional: true),
        cram: file("*.cram", optional: true),
        metrics: file("*.metrics.txt"),
    )

    script:
    def args = biobambam_bamsormadup_args ?: ''
    def args2 = biobambam_bamsormadup_args2 ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("outputformat=cram") ? "cram" : "bam"
    def input_string = bams.join(" I=")
    if (args.contains("outputformat=cram") && fasta == null) {
        error("Reference required for CRAM output.")
    }

    """
    bamcat \\
        I=${input_string} \\
        level=0 \\
    | bamcollate2 \\
        level=0 \\
        ${args2} \\
    | bamsormadup \\
        ${args} \\
        M=${prefix}.metrics.txt \\
        tmpfile=${prefix} \\
        threads=${task.cpus} \\
        > ${prefix}.${suffix}
    """

    stub:
    def args = biobambam_bamsormadup_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("outputformat=cram") ? "cram" : "bam"
    if (args.contains("outputformat=cram") && fasta == null) {
        error("Reference required for CRAM output.")
    }

    """
    touch ${prefix}.${suffix}
    touch ${prefix}.metrics.txt
    """
}
