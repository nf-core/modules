// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CENTRIFUGER_QUANTIFICATION {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        classification_file: Path,
        db: Path?,
        taxonomy_nodes: Path?,
        taxonomy_names: Path?,
        size_table: Path?,
        centrifuger_quantification_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report_file: file("*.tsv"),
    )

    script:
    def args = centrifuger_quantification_args ?: ''
    def prefix = output_prefix ?: id
    // include -x option with index prrefix or use specified files
    def db_arg = ""
    if (db) {
        db_arg = " -x `find -L ${db} -name '*.1.cfr' -not -name '._*'  | sed 's/\\.1.cfr\$//'`"
    }
    else {
        def tax_arg = taxonomy_nodes ? "--taxonomy-tree ${taxonomy_nodes}" : ""
        def name_arg = taxonomy_names ? "--name-table ${taxonomy_names}" : ""
        def size_arg = size_table ? "--size-table ${size_table}" : ""
        db_arg = "${tax_arg} ${name_arg} ${size_arg}"
    }

    """
    centrifuger-quant \\
        ${db_arg} \\
        -c ${classification_file} \\
        ${args} > ${prefix}.tsv
    """

    stub:
    def args = centrifuger_quantification_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    #output
    echo "" > ${prefix}.tsv
    """
}
