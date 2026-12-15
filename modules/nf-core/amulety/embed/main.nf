// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMULETY_EMBED {
    tag id
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tsv: Path,
        chain: String,
        model: String,
        amulety_embed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        embedding: file("${prefix}.tsv"),
        embedding_metadata: file("*metadata.tsv"),
    )

    script:
    def args = amulety_embed_args ?: ''
    prefix = output_prefix ?: id
    if ("${tsv}" == "${prefix}.tsv") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    TRANSFORMERS_CACHE="./cache" amulety \\
        embed \\
        ${args} \\
        --input-airr ${tsv} \\
        --chain ${chain} \\
        --model ${model} \\
        --output-file-path ${prefix}.tsv
    """

    stub:
    prefix = output_prefix ?: id
    if ("${tsv}" == "${prefix}.tsv") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.tsv
    touch ${prefix}_metadata.tsv
    """
}
