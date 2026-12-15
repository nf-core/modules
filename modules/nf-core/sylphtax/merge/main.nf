// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SYLPHTAX_MERGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sylphtax_reports: List<Path>,
        data_type: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    export SYLPH_TAXONOMY_CONFIG="/tmp/config.json"
    sylph-tax \\
        merge \\
        ${sylphtax_reports.join(' ')} \\
        --column ${data_type} \\
        --output ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    export SYLPH_TAXONOMY_CONFIG="/tmp/config.json"
    touch ${prefix}.tsv
    """
}
