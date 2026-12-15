// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METHURATOR_PLOT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        summary_report: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        plots: files("plots/*.html"),
    )

    script:
    """
    methurator plot \\
        --summary ${summary_report} \\
        --outdir .

    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir plots/
    touch plots/${prefix}.html

    """
}
