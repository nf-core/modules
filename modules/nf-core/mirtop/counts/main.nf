// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIRTOP_COUNTS {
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
        mirtop_counts_args: String?
    )

    output:
    record(
        id: id,
        tsv: file("counts/*.tsv"),
    )

    script:
    def args = mirtop_counts_args ?: ''
    """
    mirtop \\
        counts \\
        ${args} \\
        --hairpin ${hairpin} \\
        --gtf ${gtf} \\
        --sps ${species} \\
        --gff ${mirtop_gff} \\
        -o counts
    """

    stub:
    """
    mkdir counts
    touch counts/mirtop.tsv
    """
}
