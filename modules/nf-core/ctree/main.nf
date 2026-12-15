// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CTREE {
    tag id
    label "process_medium"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ctree_input: Path,
        ctree_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/main_script.R", checkIfExists: true), 'main_script.R'

    output:
    record(
        id: id,
        ctree_rds: files("**ctree_{mobster,VIBER,pyclonevi}.rds", optional: true),
        ctree_plots_rds: files("**ctree_{mobster,VIBER,pyclonevi}_plots.rds", optional: true),
        ctree_report_rds: files("**ctree_{mobster,VIBER,pyclonevi}_report.rds", optional: true),
        ctree_report_pdf: files("**ctree_{mobster,VIBER,pyclonevi}_report.pdf", optional: true),
        ctree_report_png: files("**ctree_{mobster,VIBER,pyclonevi}_report.png", optional: true),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./main_script.R '${ctree_input.name}' '${prefix}' '${ctree_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """

    # outputs for mobster rds input
    mkdir stub/
    touch stub/${prefix}_ctree_mobster.rds
    touch stub/${prefix}_ctree_mobster_plots.rds
    touch stub/${prefix}_ctree_mobster_report.rds
    touch stub/${prefix}_ctree_mobster_report.pdf
    touch stub/${prefix}_ctree_mobster_report.png

    # outputs for pyclonevi tsv input
    touch ${prefix}_ctree_pyclonevi.rds
    touch ${prefix}_ctree_pyclonevi_plots.rds
    touch ${prefix}_ctree_pyclonevi_report.rds
    touch ${prefix}_ctree_pyclonevi_report.pdf
    touch ${prefix}_ctree_pyclonevi_report.png

    # outputs for VIBER rds input
    touch ${prefix}_ctree_VIBER.rds
    touch ${prefix}_ctree_VIBER_plots.rds
    touch ${prefix}_ctree_VIBER_report.pdf
    touch ${prefix}_ctree_VIBER_report.png
    touch ${prefix}_ctree_VIBER_report.rds
    """
}
