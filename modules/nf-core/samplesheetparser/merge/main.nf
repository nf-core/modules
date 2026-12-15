// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMPLESHEETPARSER_MERGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheets: List<Path>,
        target_version: String,
        samplesheetparser_merge_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs samplesheets, 'input*/*'

    output:
    record(
        id: id,
        samplesheet: file("*.merged.csv"),
        json: file("*.merge.json"),
    )

    script:
    def args = samplesheetparser_merge_args ?: ''
    def prefix = output_prefix ?: id
    def to_norm = target_version.toLowerCase()
    def sheets = samplesheets
    if (!['v1', 'v2'].contains(to_norm)) {
        error("target_version must be 'v1' or 'v2', got: ${target_version}")
    }
    if (sheets.size() < 2) {
        error("SAMPLESHEETPARSER_MERGE requires at least two input sheets, got ${sheets.size()}")
    }
    // samplesheet-parser >=2.5.2 exits 0 on a successful merge (warnings are
    // advisory) and non-zero only on conflicts (1) or hard errors (2), so no
    // exit-code handling is needed here.
    """
    samplesheet merge \\
        --to ${to_norm} \\
        --output ${prefix}.merged.csv \\
        --format json \\
        ${args} \\
        ${samplesheets.join(' ')} > ${prefix}.merge.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.merged.csv
    touch ${prefix}.merge.json
    """
}
