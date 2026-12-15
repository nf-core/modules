// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LTRHARVEST {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        ltrharvest_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff3: file("*.gff3"),
        scn: file("*.scn"),
    )

    script:
    def args = ltrharvest_args ?: ''
    def prefix = output_prefix ?: id
    """
    LTR_HARVEST_parallel \\
        -seq ${fasta} \\
        ${args} \\
        -threads ${task.cpus}

    mv "${fasta}.harvest.combine.gff3" \\
        "${prefix}.gff3"

    mv "${fasta}.harvest.combine.scn" \\
        "${prefix}.scn"
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.gff3"
    touch "${prefix}.scn"
    """
}
