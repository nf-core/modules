// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVTK_STANDARDIZE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        fai: Path?,
        caller: String,
        svtk_standardize_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = svtk_standardize_args ?: ''
    def prefix = output_prefix ?: id
    def contigs = fai ? "--contigs ${fai}" : ""

    if ("${input}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    svtk standardize \\
        ${args} \\
        ${contigs} \\
        ${input} \\
        ${prefix}.vcf.gz \\
        ${caller}

    """

    stub:
    def prefix = output_prefix ?: id
    if ("${input}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    echo "" | gzip > ${prefix}.vcf.gz

    """
}
