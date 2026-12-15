// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIRTOP_GFF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        hairpin: Path,
        gtf: Path,
        species: String,
        mirtop_gff_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("mirtop/*mirtop.gff"),
    )

    script:
    def args = mirtop_gff_args ?: ''
    def prefix = output_prefix ?: id
    """
    mirtop \\
        gff \\
        ${args} \\
        --sps ${species} \\
        --hairpin ${hairpin} \\
        --gtf ${gtf} \\
        -o mirtop \\
        ${bam.join(' ')}

    mv mirtop/mirtop.gff mirtop/${prefix}_mirtop.gff
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir mirtop
    touch mirtop/${prefix}_mirtop.gff
    """
}
