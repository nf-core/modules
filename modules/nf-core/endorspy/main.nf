// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ENDORSPY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        stats_raw: Path?,
        stats_qualityfiltered: Path?,
        stats_deduplicated: Path?,
        endorspy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*_mqc.json"),
    )

    script:
    def args = endorspy_args ?: ''
    def prefix = output_prefix ?: id
    def optionalraw = stats_raw ? "-r ${stats_raw}" : ''
    def optionalqualityfiltered = stats_qualityfiltered ? "-q ${stats_qualityfiltered}" : ''
    def optionaldeduplicated = stats_deduplicated ? "-d ${stats_deduplicated}" : ''

    if (stats_qualityfiltered && !stats_raw && !stats_deduplicated) {
        error("ERROR: only input channel stats_qualityfiltered provided. No stats can be calculated. Add at least one additional input channel: stats_raw or stats_deduplicated")
    }

    """
    endorspy \\
        ${optionalraw} \\
        ${optionalqualityfiltered} \\
        ${optionaldeduplicated} \\
        ${args} \\
        -o json \\
        -n ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_mqc.json
    """
}
