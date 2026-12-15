// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RRNATRANSCRIPTS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/get_rrna_transcripts.py", checkIfExists: true), 'get_rrna_transcripts.py'

    output:
    record(
        id: id,
        rrna_gtf: file('*_rrna_intervals.gtf'),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./get_rrna_transcripts.py '${gtf.name}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_rrna_intervals.gtf
    """
}
