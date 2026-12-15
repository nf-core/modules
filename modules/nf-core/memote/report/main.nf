// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MEMOTE_REPORT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        model: Path,
        memote_report_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.html"),
    )

    script:
    def args = memote_report_args ?: ''
    def prefix = output_prefix ?: id
    """
    export HOME=\${PWD}
    export COBRA_SOLVER=glpk_exact

    memote report snapshot \\
        --filename ${prefix}.html \\
        ${args} \\
        ${model}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    export HOME=\${PWD}
    export COBRA_SOLVER=glpk_exact

    touch ${prefix}.html
    """
}
