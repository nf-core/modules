// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAPPY_REPORT {
    tag id
    label 'process_single'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        csv: List<Path>,
        csv_meta: List<Map<String, String>>,
        happy_report_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*.html"),
    )

    script:
    def args = happy_report_args ?: ''
    def prefix = output_prefix ?: id
    if (csv.size() == 0) {
        error("HAPPY_REPORT: 'csv' must contain at least one file")
    }
    if (csv_meta.size() != csv.size()) {
        error("HAPPY_REPORT: 'csv_meta' and 'csv' must be the same length (got ${csv_meta.size()} csv_meta entries, ${csv.size()} files)")
    }
    def labelled_csv = (0..<csv
        .size())
        .collect { i -> csv_meta[i].comparison_method ? "${csv_meta[i].method}_${csv_meta[i].comparison_method}:${csv[i]}" : "${csv_meta[i].method}:${csv[i]}" }
        .join(' ')
    """
    rep.py \\
        ${args} \\
        ${labelled_csv} \\
        -o ${prefix}.html
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.html
    """
}
