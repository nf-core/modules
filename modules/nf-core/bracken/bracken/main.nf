// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BRACKEN_BRACKEN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        kraken_report: Path,
        database: Path,
        bracken_bracken_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reports: file(bracken_report),
        txt: file(bracken_kraken_style_report),
    )

    script:
    def args = bracken_bracken_args ?: ""
    def prefix = output_prefix ?: id
    bracken_report = "${prefix}.tsv"
    bracken_kraken_style_report = "${prefix}.kraken2.report_bracken.txt"
    """
    bracken \\
        ${args} \\
        -d '${database}' \\
        -i '${kraken_report}' \\
        -o '${bracken_report}' \\
        -w '${bracken_kraken_style_report}'
    """

    stub:
    def prefix = output_prefix ?: id
    bracken_report = "${prefix}.tsv"
    bracken_kraken_style_report = "${prefix}.kraken2.report_bracken.txt"
    """
    touch '${bracken_report}'
    touch '${bracken_kraken_style_report}'
    """
}
