// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STAPHSCAN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: List<Path>,
        staphscan_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: files("*.tsv"),
    )

    script:
    def args = staphscan_args ?: ''
    def prefix = output_prefix ?: id
    """
    staphscan \\
        ${args} \\
        -o ${prefix}_outdir \\
        --report ${prefix}_summary.tsv \\
        -i ${fastas.join(' ')}
    mv ${prefix}_outdir/*.tsv . || true
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_summary.tsv
    """
}
