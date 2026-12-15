// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NGSBITS_BEDCOVERAGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        reads_index: List<Path>,
        bed: Path,
        fasta: Path?,
        fai: Path,
        ngsbits_bedcoverage_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = ngsbits_bedcoverage_args ?: ''
    def prefix = output_prefix ?: id
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def reference = fasta ? "-ref ${fasta}" : ""

    """
    BedCoverage \\
        ${args} \\
        -threads ${task.cpus} \\
        -bam ${reads.join(' ')} \\
        -in ${bed} \\
        -out ${prefix}.bed \\
        ${reference}

    """

    stub:
    def prefix = output_prefix ?: id
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bed

    """
}
