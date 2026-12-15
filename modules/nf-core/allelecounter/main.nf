// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ALLELECOUNTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        loci: Path,
        fasta: Path?,
        allelecounter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        allelecount: file("*.alleleCount"),
    )

    script:
    def args = allelecounter_args ?: ''
    def prefix = output_prefix ?: id
    def reference_options = fasta ? "-r ${fasta}" : ""
    """
    alleleCounter \\
        ${args} \\
        -l ${loci} \\
        -b ${input} \\
        ${reference_options} \\
        -o ${prefix}.alleleCount
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.alleleCount
    """
}
