// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEQC_READDUPLICATION {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        rseqc_readduplication_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        seq_xls: file("*seq.DupRate.xls"),
        pos_xls: file("*pos.DupRate.xls"),
        pdf: file("*.pdf"),
        rscript: file("*.r"),
    )

    script:
    def args = rseqc_readduplication_args ?: ''
    def prefix = output_prefix ?: id
    """
    read_duplication.py \\
        -i ${bam} \\
        -o ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.seq.DupRate.xls
    touch ${prefix}.pos.DupRate.xls
    touch ${prefix}.DupRate_plot.pdf
    touch ${prefix}.DupRate_plot.r
    """
}
