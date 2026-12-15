// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RSEQC_TIN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        bed: Path,
        rseqc_tin_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
        xls: file("*.xls"),
    )

    script:
    def args = rseqc_tin_args ?: ''
    def prefix = output_prefix ?: id
    """
    tin.py \\
        -i ${bam} \\
        -r ${bed} \\
        ${args}

    mv ${bam.baseName}.summary.txt ${prefix}.summary.txt
    mv ${bam.baseName}.tin.xls ${prefix}.tin.xls
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.summary.txt
    touch ${prefix}.tin.xls
    """
}
