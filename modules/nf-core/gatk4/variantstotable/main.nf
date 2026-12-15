// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_VARIANTSTOTABLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        arguments_file: Path?,
        include_intervals: Path?,
        exclude_intervals: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        gatk4_variantstotable_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        table: file("*.tsv")
    )

    script:
    def args = gatk4_variantstotable_args ?: ''
    def prefix = output_prefix ?: id
    def arguments_file_arg = arguments_file ? "--arguments_file ${arguments_file}" : ""
    def include_intervals_arg = include_intervals ? "-L ${include_intervals}" : ""
    def exclude_intervals_arg = exclude_intervals ? "-XL ${exclude_intervals}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK VariantsToTable] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        VariantsToTable \\
        ${args} \\
        --variant ${vcf} \\
        --output ${prefix}.tsv \\
        --reference ${fasta} \\
        --tmp-dir . \\
        ${arguments_file_arg} \\
        ${include_intervals_arg} \\
        ${exclude_intervals_arg}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
