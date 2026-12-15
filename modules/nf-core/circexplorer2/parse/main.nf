// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CIRCEXPLORER2_PARSE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fusions: Path,
        circexplorer2_parse_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        junction: file("*.bed"),
    )

    script:
    def args = circexplorer2_parse_args ?: ''
    def prefix = output_prefix ?: id
    def aligner = "${fusions}".endsWith(".junction") ? "-t STAR" : "${fusions}".endsWith(".txt") ? "-t MapSplice" : "${fusions}".endsWith(".bam") ? "-t BWA" : "-t segemehl"
    if ("${fusions}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    CIRCexplorer2 \\
        parse \\
        ${aligner} \\
        ${fusions} \\
        -b ${prefix}.bed \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
