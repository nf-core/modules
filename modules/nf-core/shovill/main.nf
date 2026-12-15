// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHOVILL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        shovill_args: String?
    )

    output:
    record(
        id: id,
        contigs: file("contigs.fa"),
        corrections: file("shovill.corrections"),
        log: file("shovill.log"),
        raw_contigs: file("{skesa,spades,megahit,velvet}.fasta"),
        gfa: file("{skesa,spades,megahit,velvet}.{fastg,gfa,LastGraph}", optional: true),
    )

    script:
    def args = shovill_args ?: ''
    def memory = task.memory.toGiga()
    """
    shovill \\
        --R1 ${reads[0]} \\
        --R2 ${reads[1]} \\
        ${args} \\
        --cpus ${task.cpus} \\
        --ram ${memory} \\
        --outdir ./ \\
        --force
    """

    stub:
    """
    touch contigs.fa
    touch shovill.corrections
    touch shovill.log
    touch spades.fasta
    """
}
