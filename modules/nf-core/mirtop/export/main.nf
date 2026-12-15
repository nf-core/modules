// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIRTOP_EXPORT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        mirtop_gff: Path,
        hairpin: Path,
        gtf: Path,
        species: String,
        mirtop_export_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("export/*_rawData.tsv", optional: true),
        fasta: file("export/*.fasta", optional: true),
        vcf: file("export/*.vcf*", optional: true),
    )

    script:
    def args = mirtop_export_args ?: '--format isomir'
    """
    mirtop \\
        export \\
        ${args} \\
        --hairpin ${hairpin}\\
        --gtf ${gtf} \\
        --sps ${species} \\
        -o export \\
        ${mirtop_gff}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir export
    touch export/${prefix}.fasta
    touch export/${prefix}.vcf
    touch export/${prefix}.tsv
    """
}
