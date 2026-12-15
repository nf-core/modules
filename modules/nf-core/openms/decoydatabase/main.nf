// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_DECOYDATABASE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        openms_decoydatabase_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        decoy_fasta: file("*.fasta"),
    )

    script:
    def args = openms_decoydatabase_args ?: ''
    def prefix = output_prefix ?: "${fasta.baseName}_decoy"

    """
    DecoyDatabase \\
        -in ${fasta} \\
        -out ${prefix}.fasta \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: "${fasta.baseName}_decoy"

    """
    touch ${prefix}.fasta
    """
}
