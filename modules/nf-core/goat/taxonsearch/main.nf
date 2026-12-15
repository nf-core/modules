// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GOAT_TAXONSEARCH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        taxa_file: Path?,
        taxon: String?,
        goat_taxonsearch_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        taxonsearch: file("*.tsv"),
    )

    script:
    def args = goat_taxonsearch_args ?: ''
    def prefix = output_prefix ?: id
    def input = taxa_file ? "-f ${taxa_file}" : "-t \"${taxon}\""
    if (!taxon && !taxa_file) {
        error("No input. Valid input: single taxon identifier or a .txt file with identifiers")
    }
    if (taxon && taxa_file) {
        error("Only one input is required: a single taxon identifier or a .txt file with identifiers")
    }
    """
    goat-cli taxon search \\
        ${args} \\
        ${input} > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    if (!taxon && !taxa_file) {
        error("No input. Valid input: single taxon identifier or a .txt file with identifiers")
    }
    if (taxon && taxa_file) {
        error("Only one input is required: a single taxon identifier or a .txt file with identifiers")
    }
    """
    touch ${prefix}.tsv
    """
}
