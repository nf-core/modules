// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_FILTERDIFFERENTIALTABLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_file: Path,
        logfc_column: String,
        fc_threshold: Float,
        fc_cardinality: String,
        stat_column: String,
        stat_threshold: Float,
        stat_cardinality: String,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/filter_differential_table.py", checkIfExists: true), 'filter_differential_table.py'

    output:
    record(
        id: id,
        filtered: file("*_filtered.tsv"),
        filtered_up: file("*_filtered_up.tsv"),
        filtered_down: file("*_filtered_down.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./filter_differential_table.py '${input_file.name}' '${logfc_column}' '${fc_threshold}' '${fc_cardinality}' '${stat_column}' '${stat_threshold}' '${stat_cardinality}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_filtered.tsv
    touch ${prefix}_filtered_up.tsv
    touch ${prefix}_filtered_down.tsv
    """
}
