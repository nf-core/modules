// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPSEQ_DOALL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        medium: Path?,
        db: Path?,
        gapseq_doall_args: String?
    )

    output:
    record(
        id: id,
        model: files("*.RDS"),
        xml: files("*.xml"),
        tbl: files("*.tbl"),
        fna: file("*.fna", optional: true),
        log: files("*.log", optional: true),
    )

    script:
    def args = gapseq_doall_args ?: ''
    def medium_arg = medium ? "-m ${medium}" : ''
    def db_arg = db ? "-D ${db}" : ''
    """
    gapseq \\
        doall \\
        -t Bacteria \\
        ${medium_arg} \\
        -K ${task.cpus} \\
        ${db_arg} \\
        ${args} \\
        ${fasta}
    """

    stub:
    def fasta_name = fasta.baseName
    """
    touch ${fasta_name}_model-filled.RDS
    touch ${fasta_name}_model-filled.xml
    touch ${fasta_name}_pathways.tbl
    touch ${fasta_name}_transporters.tbl
    touch ${fasta_name}.fna
    touch ${fasta_name}.log
    """
}
