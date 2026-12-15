// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMREADCOUNT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        reference: Path,
        bed: Path,
        bamreadcount_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        rc: file("*.rc"),
    )

    script:
    def args = bamreadcount_args ?: ''
    def prefix = output_prefix ?: id
    """
    bam-readcount \\
        ${args} \\
        -w 1 \\
        -f ${reference} \\
        -l ${bed} \\
        ${bam} \\
        > ${prefix}.rc

    """

    stub:
    def args = bamreadcount_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.rc
    """
}
