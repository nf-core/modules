// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNAPALIGNER_INDEX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        altcontigfile: Path?,
        nonaltcontigfile: Path?,
        altliftoverfile: Path?,
        snapaligner_index_args: String?
    )

    output:
    record(
        id: id,
        index: file("snap", type: 'dir'),
    )

    script:
    def args = snapaligner_index_args ?: ''
    def altcontigfile_arg = altcontigfile ? "-altContigFile ${altcontigfile}" : ''
    def nonaltcontigfile_arg = nonaltcontigfile ? "-nonAltContigFile ${nonaltcontigfile}" : ''
    def altliftoverfile_arg = altliftoverfile ? "-altLiftoverFile ${altliftoverfile}" : ''
    """
    mkdir snap

    snap-aligner \\
        index \\
        ${fasta} \\
        snap \\
        -t${task.cpus} \\
        ${altcontigfile_arg} \\
        ${nonaltcontigfile_arg} \\
        ${altliftoverfile_arg} \\
        ${args}
    """

    stub:
    """
    mkdir snap
    echo "Genome" > snap/Genome
    echo "GenomeIndex" > snap/GenomeIndex
    echo "GenomeIndexHash" > snap/GenomeIndexHash
    echo "OverflowTable" > snap/OverflowTable
    """
}
