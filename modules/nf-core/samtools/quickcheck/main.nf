// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_QUICKCHECK {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        samtools_quickcheck_args: String?
    )

    output:
    record(
        id: id,
        bam: tuple(file(bam.name), env('EXIT_CODE')),
    )

    script:
    def args = samtools_quickcheck_args ?: ''
    """
    samtools quickcheck \\
        ${args} \\
        ${bam} || EXIT_CODE=\$?

    EXIT_CODE=\${EXIT_CODE:-0}
    """

    stub:
    def args = samtools_quickcheck_args ?: ''
    """
    EXIT_CODE=0
    echo ${args}
    """
}
