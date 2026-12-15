// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LTRFINDER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        ltrfinder_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        scn: file("*.scn"),
        gff: file("*.gff3"),
    )

    script:
    def args = ltrfinder_args ?: ''
    def prefix = output_prefix ?: id
    """
    LTR_FINDER_parallel \\
        -seq ${fasta} \\
        -threads ${task.cpus} \\
        ${args}

    mv "${fasta}.finder.combine.scn"    "${prefix}.scn"
    mv "${fasta}.finder.combine.gff3"   "${prefix}.gff3"
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.scn"
    touch "${prefix}.gff3"
    """
}
