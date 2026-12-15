// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENMAP_MAP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        index: Path,
        regions: Path?,
        genmap_map_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        wig: file("*.wig", optional: true),
        bedgraph: file("*.bedgraph", optional: true),
        txt: file("*.txt", optional: true),
        csv: file("*.csv", optional: true)
    )

    script:
    def args   = genmap_map_args ?: ''
    def prefix = output_prefix ?: "${id}_map"
    def bed    = regions ? "--selection ${regions}" : ""

    if ("${index}" == "${prefix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    genmap \\
        map \\
        ${args} \\
        ${bed} \\
        --threads ${task.cpus} \\
        --index ${index} \\
        --output ${prefix}
    """

    stub:
    def args       = genmap_map_args ?: ''
    def prefix     = output_prefix ?: "${id}_map"
    def token_args = args.tokenize(" ")
    def wig = token_args.contains("-w")  || token_args.contains("--wig")      ? "touch ${prefix}.wig"       : ""
    def bg  = token_args.contains("-bg") || token_args.contains("--bedgraph") ? "touch ${prefix}.bedgraph"  : ""
    def txt = token_args.contains("-t")  || token_args.contains("--txt")      ? "touch ${prefix}.txt"       : ""
    def csv = token_args.contains("-d")  || token_args.contains("--csv")      ? "touch ${prefix}.csv"       : ""

    if ("${index}" == "${prefix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ${wig}
    ${bg}
    ${txt}
    ${csv}
    """
}
