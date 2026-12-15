// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVIM_ALIGNMENT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        svim_alignment_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def args = svim_alignment_args ?: ''
    def prefix = output_prefix ?: id
    """
    export MPLCONFIGDIR=\$(mktemp -d)

    svim alignment \\
        ${args} \\
        ${prefix} \\
        ${bam} \\
        ${fasta}

    mv ${prefix}/variants.vcf ${prefix}.vcf

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.vcf"
    """
}
