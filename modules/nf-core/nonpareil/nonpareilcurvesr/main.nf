// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NONPAREIL_NONPAREILCURVESR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        npos: List<Path>,
        nonpareil_nonpareilcurvesr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json", optional: true),
        tsv: file("*.tsv", optional: true),
        csv: file("*.csv", optional: true),
        pdf: file("*.pdf", optional: true),
    )

    script:
    def args = nonpareil_nonpareilcurvesr_args ?: ''
    def prefix = output_prefix ?: id

    """
    NonpareilCurves.R \\
        ${args} \\
        --json ${prefix}.json \\
        --tsv ${prefix}.tsv \\
        --csv ${prefix}.csv \\
        --pdf ${prefix}.pdf \\
        ${npos.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.json
    touch ${prefix}.tsv
    touch ${prefix}.csv
    touch ${prefix}.pdf
    """
}
