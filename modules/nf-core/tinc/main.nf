// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TINC {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumour_sample: String,
        normal_sample: String,
        cna_rds: Path,
        vcf_rds: Path,
        tinc_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/main_script.R", checkIfExists: true), 'main_script.R'

    output:
    record(
        id: id,
        rds: file("*_fit.rds"),
        plot_rds: file("*_plot.rds"),
        plot_pdf: file("*.pdf"),
        tinc_csv: file("*_qc.csv"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./main_script.R '${cna_rds.name}' '${vcf_rds.name}' '${tumour_sample}' '${normal_sample}' '${tinc_args ?: ''}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_fit.rds
    touch ${prefix}_plot.rds
    touch ${prefix}.pdf
    touch ${prefix}_qc.csv
    """
}
