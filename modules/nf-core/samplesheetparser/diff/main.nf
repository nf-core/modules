// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMPLESHEETPARSER_DIFF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        old_sheet: Path,
        new_sheet: Path,
        samplesheetparser_diff_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs old_sheet, 'old/*'
    stageAs new_sheet, 'new/*'

    output:
    record(
        id: id,
        json: file("*.diff.json"),
    )

    script:
    def args = samplesheetparser_diff_args ?: ''
    def prefix = output_prefix ?: id
    """
    samplesheet diff \\
        ${args} \\
        ${old_sheet} ${new_sheet} > ${prefix}.diff.json || true
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.diff.json
    """
}
