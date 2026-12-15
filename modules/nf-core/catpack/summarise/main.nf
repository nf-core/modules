// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CATPACK_SUMMARISE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        classification: Path,
        contigs: Path?,
        catpack_summarise_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def args = catpack_summarise_args ?: ''
    def prefix = output_prefix ?: id
    if (classification.name == "${prefix}.txt") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def insert_contigs = contigs != null ? "-c ${contigs}" : ''
    """
    CAT_pack summarise \\
        ${args} \\
        -i ${classification} \\
        ${insert_contigs} \\
        -o ${prefix}.txt
    """

    stub:
    def args = catpack_summarise_args ?: ''
    def prefix = output_prefix ?: id
    if (classification.name == "${prefix}.txt") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def insert_contigs = contigs != null ? "-c ${contigs}" : ''
    """
    echo "CAT_pack summarise \\
        ${args} \\
        -i ${classification} \\
        ${insert_contigs} \\
        -o ${prefix}.txt"

    touch ${prefix}.txt
    """
}
