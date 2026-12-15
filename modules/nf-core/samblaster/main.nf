// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMBLASTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        samblaster_args: String?,
        samtools_view_args: String?,
        samtools_view_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = samblaster_args ?: ''
    def args2 = samtools_view_args ?: ''
    def args3 = samtools_view_args2 ?: ''
    def prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    samtools view -h ${args2} ${bam} | \\
    samblaster ${args} | \\
    samtools view ${args3} -Sb - >${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch "${prefix}.bam"
    """
}
