// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIDSS_GENERATEPONBEDPE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path?,
        bedpe: Path?,
        bed: Path?,
        fasta: Path,
        fai: Path,
        bwa_index: Path?,
        gridss_generateponbedpe_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedpe: file("*.bedpe"),
        bed: file("*.bed"),
    )

    script:
    def args = gridss_generateponbedpe_args ?: ''
    def prefix = output_prefix ?: id
    def vcf_command = vcf ? "INPUT=${vcf}" : ""
    def bedpe_command = bedpe ? "INPUT_BEDPE=${bedpe}" : ""
    def bed_command = bed ? "INPUT_BED=${bed}" : ""
    def bwa = bwa_index ? "cp -s ${bwa_index}/* ." : ""
    def ref = bwa_index ? "REFERENCE_SEQUENCE=${fasta}" : ""
    """
    ${bwa}
    GeneratePonBedpe \\
        ${vcf_command} \\
        ${bedpe_command} \\
        ${bed_command} \\
        ${ref} \\
        OUTPUT_BEDPE=${prefix}.bedpe \\
        OUTPUT_BED=${prefix}.bed \\
        THREADS=${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bedpe
    touch ${prefix}.bed
    """
}
