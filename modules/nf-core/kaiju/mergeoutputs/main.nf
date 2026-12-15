// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KAIJU_MERGEOUTPUTS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        kaiju: Path,
        kraken: Path,
        db: Path?,
        kaiju_mergeoutputs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        merged: file("${prefix}.tsv"),
    )

    script:
    def args = kaiju_mergeoutputs_args ?: ''
    prefix = output_prefix ?: id
    def dbnodes = db ? "-t \"\$(find -L '${db}' -name '*nodes.dmp' | head -n 1)\"" : ''

    if ("${kaiju}" == "${prefix}.tsv") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${kraken}" == "${prefix}.tsv") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    kaiju-mergeOutputs \\
        ${args} \\
        -i <(sort -T . -k2,2 "${kaiju}") \\
        -j <(sort -T . -k2,2 "${kraken}") \\
        -o "${prefix}.tsv" \\
        ${dbnodes}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}.tsv"
    """
}
