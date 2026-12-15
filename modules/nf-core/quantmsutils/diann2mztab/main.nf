// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process QUANTMSUTILS_DIANN2MZTAB {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        report: Path,
        report_pg: Path,
        report_pr: Path,
        exp_design: Path,
        ms_information: Path,
        fasta: Path,
        quantmsutils_diann2mztab_args: String?
    )

    output:
    record(
        id: id,
        out_msstats: file("*msstats_in.csv"),
        out_triqler: file("*triqler_in.tsv"),
        out_mztab: file("*.mzTab", optional: true),
        log: file("*.log"),
    )

    script:
    def args = quantmsutils_diann2mztab_args ?: ''
    """
    quantmsutilsc diann2mztab \\
        --folder ./ \\
        --exp_design ${exp_design} \\
        ${args} \\
        2>&1 | tee convert_report.log
    """

    stub:
    """
    touch test_sample_msstats_in.csv
    touch test_sample_triqler_in.tsv
    touch test_sample.mzTab
    touch convert_report.log
    """
}
