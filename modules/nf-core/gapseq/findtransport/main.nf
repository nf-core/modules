// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPSEQ_FINDTRANSPORT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gapseq_findtransport_args: String?
    )

    output:
    record(
        id: id,
        tbl: file("*.tbl"),
        fna: file("*.fna", optional: true),
        log: file("*.log", optional: true),
    )

    script:
    def args = gapseq_findtransport_args ?: ''
    """
    export LANG=C
    export LC_ALL=C
    export TZ=UTC
    export R_LIBS_USER=
    gapseq \\
        find-transport \\
        -K ${task.cpus} \
        ${args} \\
        ${fasta}
    """

    stub:
    def fasta_name = fasta.baseName
    """
    touch ${fasta_name}_transporters.tbl
    """
}
