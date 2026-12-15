// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NGSBITS_BEDANNOTATEGC {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        fasta: Path,
        fai: Path,
        ngsbits_bedannotategc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.bed"),
    )

    script:
    def args = ngsbits_bedannotategc_args ?: ''
    def prefix = output_prefix ?: id
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    BedAnnotateGC \\
        ${args} \\
        -in ${bed} \\
        -out ${prefix}.bed \\
        -ref ${fasta}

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
