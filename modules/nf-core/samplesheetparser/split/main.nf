// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMPLESHEETPARSER_SPLIT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samplesheet: Path,
        by: String,
        to: String,
        samplesheetparser_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        samplesheets: files("split/*.csv"),
        json: file("*.split.json"),
    )

    script:
    def args = samplesheetparser_split_args ?: ''
    def prefix = output_prefix ?: id
    def by_norm = by.toLowerCase()
    def to_norm = to.toLowerCase()
    if (!['project', 'lane'].contains(by_norm)) {
        error("by must be 'project' or 'lane', got: ${by}")
    }
    if (!['v1', 'v2'].contains(to_norm)) {
        error("to must be 'v1' or 'v2', got: ${to}")
    }
    // samplesheet-parser >=2.5.2 exits 0 on a successful split (warnings are
    // advisory), so no exit-code handling is needed here.
    """
    mkdir -p split

    samplesheet split \\
        --by ${by_norm} \\
        --to ${to_norm} \\
        --output-dir split \\
        --format json \\
        ${args} \\
        ${samplesheet} > ${prefix}.split.json
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p split
    touch split/stub_SampleSheet.csv
    touch ${prefix}.split.json
    """
}
