// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SUPPA_PSIPEREVENT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        expression: Path,
        ioe: Path,
        total_filter: Integer,
        suppa_psiperevent_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        psi: file("*.psi"),
    )

    script:
    def args = suppa_psiperevent_args ?: ''
    def prefix = output_prefix ?: id
    """
    suppa.py \\
        psiPerEvent \\
        --ioe-file ${ioe} \\
        --expression-file ${expression} \\
        --total-filter ${total_filter} \\
        --output-file ${prefix} \\
        ${args}
    """

    stub:
    def args = suppa_psiperevent_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.psi
    """
}
