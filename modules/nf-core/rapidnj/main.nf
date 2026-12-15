// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAPIDNJ {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        rapidnj_args: String?
    )

    output:
    record(
        id: id,
        stockholm_alignment: file("*.sth"),
        phylogeny: file("*.tre"),
    )

    script:
    def args = rapidnj_args ?: ''
    """
    python \\
        -c 'from Bio import SeqIO; SeqIO.convert("${alignment}", "fasta", "alignment.sth", "stockholm")'

    rapidnj \\
        alignment.sth \\
        ${args} \\
        -i sth \\
        -c ${task.cpus} \\
        -x rapidnj_phylogeny.tre
    """

    stub:
    """
    touch alignment.sth
    touch rapidnj_phylogeny.tre
    """
}
