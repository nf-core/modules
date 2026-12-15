// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.


nextflow.enable.types = true

process HOMER_MAKETAGDIRECTORY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        fasta: Path,
        homer_maketagdirectory_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tagdir: file("*_tagdir"),
        taginfo: file("*_tagdir/tagInfo.txt"),
    )

    script:
    def args = homer_maketagdirectory_args ?: ''
    def prefix = output_prefix ?: id
    """
    makeTagDirectory \\
        ${prefix}_tagdir \\
        -genome ${fasta} \\
        ${args} \\
        ${bam.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    mkdir ${prefix}_tagdir/

    touch ${prefix}_tagdir/${fasta.baseName}.1.tags.tsv
    touch ${prefix}_tagdir/tagAutocorrelation.txt
    touch ${prefix}_tagdir/tagCountDistribution.txt
    touch ${prefix}_tagdir/tagInfo.txt
    touch ${prefix}_tagdir/tagLengthDistribution.txt
    """
}
