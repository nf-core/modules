// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR_MBIAS {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        rastair_mbias_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.rastair_mbias.txt"),
    )

    script:
    def args = rastair_mbias_args ?: ''
    def prefix = output_prefix ?: id

    """
    rastair mbias \\
        ${args} \\
        --threads ${task.cpus} \\
        --fasta-file ${fasta} \\
        ${bam} > ${prefix}.rastair_mbias.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.rastair_mbias.txt
    """
}
