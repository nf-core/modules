// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METHYLDACKEL_MBIAS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        methyldackel_mbias_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.mbias.txt"),
    )

    script:
    def args = methyldackel_mbias_args ?: ''
    def prefix = output_prefix ?: id
    """
    MethylDackel mbias \\
        ${args} \\
        ${fasta} \\
        ${bam} \\
        ${prefix} \\
        --txt \\
        > ${prefix}.mbias.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.mbias.txt
    """
}
