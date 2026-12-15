// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EPANG_FILTERQUERY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reference: Set<Path>,
        query: Set<Path>,
        min_query_columns: Integer,
        min_reference_coverage: Float,
        output_prefix: String?
    )

    stage:
    stageAs reference, 'reference/*'
    stageAs query, 'query/*'
    stageAs file("${moduleDir}/scripts/filterquery.sh", checkIfExists: true), 'filterquery.sh'

    output:
    record(
        id: id,
        query: file("*.query.fasta.gz", optional: true),
        table: file("*.filterquery.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    if (min_query_columns < 1) {
        error("EPANG_FILTERQUERY: min_query_columns must be at least 1, the lowest value EPA-ng accepts (got ${min_query_columns})")
    }
    if (min_reference_coverage < 0 || min_reference_coverage > 1) {
        error("EPANG_FILTERQUERY: min_reference_coverage must be between 0 and 1 (got ${min_reference_coverage})")
    }
    """
    ./filterquery.sh '${min_query_columns}' '${min_reference_coverage}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.query.fasta.gz
    printf 'query\\treference_columns\\tquery_columns\\treference_coverage\\tkept\\n' > ${prefix}.filterquery.tsv
    """
}
