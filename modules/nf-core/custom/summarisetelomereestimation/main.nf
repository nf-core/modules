// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_SUMMARISETELOMEREESTIMATION {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        length_tsv: Path,
        content_tsv: Path?,
        length_tool: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/summarisetelomereestimation.py", checkIfExists: true), 'summarisetelomereestimation.py'

    output:
    record(
        id: id,
        summary: file("*_telomere_summary.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./summarisetelomereestimation.py '${prefix}' '${length_tool ?: ''}' '${length_tsv}' '${content_tsv?.name ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_telomere_summary.tsv
    """
}
