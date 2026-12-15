// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GSTAMA_MERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Set<Path>,
        filelist: Path,
        gstama_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
        gene_report: file("*_gene_report.txt"),
        merge: file("*_merge.txt"),
        trans_report: file("*_trans_report.txt"),
    )

    script:
    def args = gstama_merge_args ?: ''
    def prefix = output_prefix ?: id
    """
    tama_merge.py \\
        -f ${filelist} \\
        -d merge_dup \\
        -p ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    touch ${prefix}_{gene_report,merge,trans_report}.txt
    """
}
