// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOTISH_QUALITY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        gtf: Path,
        ribotish_quality_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        distribution: file("*.txt"),
        pdf: file("*.pdf"),
        offset: file("*.para.py"),
    )

    script:
    def args = ribotish_quality_args ?: ''
    def prefix = output_prefix ?: id
    """
    ribotish quality \\
        -b ${bam} \\
        -g ${gtf} \\
        -o ${prefix}_qual.txt \\
        -f ${prefix}_qual.pdf \\
        -r ${prefix}.para.py \\
        -p ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_qual.txt ${prefix}_qual.pdf ${prefix}.para.py
    """
}
