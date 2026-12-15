// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IVAR_VARIANTS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        fai: Path,
        gff: Path?,
        save_mpileup: Boolean,
        ivar_variants_args: String?,
        samtools_mpileup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
        mpileup: file("*.mpileup", optional: true),
    )

    script:
    def args = ivar_variants_args ?: ''
    def args2 = samtools_mpileup_args ?: ''
    def prefix = output_prefix ?: id
    def features = gff ? "-g ${gff}" : ""
    def mpileup_cmd = save_mpileup ? "| tee ${prefix}.mpileup" : ""
    """
    samtools \\
        mpileup \\
        ${args2} \\
        --reference ${fasta} \\
        ${bam} \\
        ${mpileup_cmd} \\
        | ivar \\
            variants \\
            ${args} \\
            ${features} \\
            -r ${fasta} \\
            -p ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    def touch_mpileup = save_mpileup ? "touch ${prefix}.mpileup" : ''
    """
    touch ${prefix}.tsv
    ${touch_mpileup}
    """
}
