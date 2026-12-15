// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMSTHIRDPARTY_PERCOLATORADAPTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        id_file: List<Path>,
        openmsthirdparty_percolatoradapter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        idxml: file("${prefix}.idXML"),
        feature_weights: file("*_feature_weights.tsv", optional: true),
    )

    script:
    def args = openmsthirdparty_percolatoradapter_args ?: ''
    prefix = output_prefix ?: "${id}_percolator"
    if (id_file.join(' ') == "${prefix}.idXML") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    PercolatorAdapter \\
        -in ${id_file.join(' ')} \\
        -out ${prefix}.idXML \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def args = openmsthirdparty_percolatoradapter_args ?: ''
    prefix = output_prefix ?: "${id}_percolator"
    if (id_file.join(' ') == "${prefix}.idXML") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo ${args}

    touch ${prefix}.idXML
    touch ${prefix}_feature_weights.tsv
    """
}
