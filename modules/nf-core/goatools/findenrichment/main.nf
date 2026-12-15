// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GOATOOLS_FINDENRICHMENT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        study_list: Path,
        population_list: Path,
        annotation: Path,
        obo: Path?,
        goslim: Path?,
        goatools_findenrichment_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv", optional: true),
    )

    script:
    def args = goatools_findenrichment_args ?: ''
    def obo_arg = obo ? "--obo ${obo}" : ""
    def goslim_arg = goslim ? "--goslim ${goslim}" : ""
    def prefix = output_prefix ?: id
    """
    goatools \\
        find_enrichment \\
        ${args} \\
        ${obo_arg} \\
        ${goslim_arg} \\
        ${study_list} \\
        ${population_list} \\
        ${annotation} \\
        --outfile ${prefix}.tsv
    """

    stub:
    def args = goatools_findenrichment_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.tsv
    """
}
