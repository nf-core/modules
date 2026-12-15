// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AMPCOMBI2_COMPLETE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        summaries: Set<Path>,
        ampcombi2_complete_args: String?
    )

    output:
    record(
        id: id,
        tsv: file("Ampcombi_summary.tsv"),
        log: file("Ampcombi_complete.log", optional: true),
    )

    script:
    def args = ampcombi2_complete_args ?: ''
    """
    ampcombi complete \\
        --summaries_files '${summaries.join("' '")}' \\
        ${args}
    """

    stub:
    """
    touch Ampcombi_summary.tsv
    """
}
