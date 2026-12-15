// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_CLEANSAM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    // input file must be sorted for index to be created
    record(
        id: String,
        bam: Path,
        fasta: Path?,
        fasta_index: Path?,
        gatk4_cleansam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        bai: file("*.bai", optional: true),
        md5: file("*.md5", optional: true),
    )

    script:
    def args = gatk4_cleansam_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK CleanSam] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData"\\
        CleanSam \\
        ${args} \\
        ${reference} \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.bam
    """

    stub:
    def args = gatk4_cleansam_args ?: ''
    def prefix = output_prefix ?: id
    def index = args.contains('--CREATE_INDEX true') ? "touch ${prefix}.bam.bai" : ""
    def md5 = args.contains('--CREATE_MD5_FILE true') ? "touch ${prefix}.md5" : ""
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam \\
    ${index} \\
    ${md5}
    """
}
