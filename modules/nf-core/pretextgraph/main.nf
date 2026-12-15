// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRETEXTGRAPH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pretext: Path,
        bedgraph: Path,
        graph_name: String,
        pretextgraph_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pretext: file("*.pretext"),
    )

    script:
    def args = pretextgraph_args ?: ''
    def prefix = output_prefix ?: "${id}_${graph_name}"
    if ("${prefix}.pretext" == "${pretext}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    zcat -f "${bedgraph}" | PretextGraph \\
        ${args} \\
        -i "${pretext}" \\
        -n "${graph_name}" \\
        -o "${prefix}.pretext"
    """

    stub:
    def prefix = output_prefix ?: "${id}_${graph_name}"
    if ("${prefix}.pretext" == "${pretext}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch "${prefix}.pretext"
    """
}
