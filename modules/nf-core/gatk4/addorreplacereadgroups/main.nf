// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_ADDORREPLACEREADGROUPS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path?,
        fasta_index: Path?,
        gatk4_addorreplacereadgroups_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam", optional: true),
        bai: file("*.bai", optional: true),
        cram: file("*.cram", optional: true)
    )

    script:
    def args = gatk4_addorreplacereadgroups_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = bam.extension
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""
    def create_index = suffix == "bam" ? "--CREATE_INDEX" : ""
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK AddOrReplaceReadGroups] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    if ("${bam}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        AddOrReplaceReadGroups \\
        ${args} \\
        ${reference} \\
        ${create_index} \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = bam.extension
    if ("${bam}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def create_index = ""
    if (suffix == "bam") {
        create_index = "touch ${prefix}.${suffix}.bai"
    }
    """
    touch ${prefix}.${suffix}
    ${create_index}
    """
}
