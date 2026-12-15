// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARRIBA_VISUALISATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path?,
        bai: Path?,
        fusions: Path,
        gtf: Path,
        protein_domains: Path?,
        cytobands: Path?,
        arriba_visualisation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: file("*.pdf"),
    )

    script:
    def args = arriba_visualisation_args ?: ''
    def arg_cytobands = cytobands ? " --cytobands=${cytobands}" : ""
    def arg_alignment = bam ? " --alignments=${bam}" : ""
    def arg_protein_domains = protein_domains ? "--proteinDomains=${protein_domains}" : ""
    def prefix = output_prefix ?: id
    """
    draw_fusions.R \\
        --fusions=${fusions} \\
        --output=${prefix}.pdf \\
        --annotation=${gtf} \\
        ${arg_alignment} \\
        ${arg_cytobands} \\
        ${arg_protein_domains} \\
        ${args}


    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pdf

    """
}
