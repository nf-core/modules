// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process XENGSORT_INDEX {
    tag "${host_fasta}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        host_fasta: List<Path>,
        graft_fasta: List<Path>,
        nobjects: Integer,
        xengsort_index_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs host_fasta, 'host/*'
    stageAs graft_fasta, 'graft/*'

    output:
    record(
        id: id,
        hash: file("*.hash"),
        info: file("*.info"),
    )

    script:
    def args = xengsort_index_args ?: ''
    def prefix = output_prefix ?: id
    def cpus = task.cpus

    // The presented thread allocation behavior is taken from the tools source code
    // https://gitlab.com/genomeinformatics/xengsort/-/blob/master/xengsort/xengsort/xengsort_index.py?ref_type=heads
    def subtables = Math.max([cpus.intdiv(2) - 1, cpus - 3, 19].min(), 1)
    if ((subtables % 2) == 0) {
        subtables += 1
    }

    def read_threads = (subtables + 10 - 1).intdiv(10)

    def split_threads = 2 * read_threads

    if ((subtables + read_threads + split_threads) >= cpus) {
        read_threads = 1
        split_threads = 2
    }
    """
    xengsort index \\
        ${args} \\
        --threads-split ${split_threads} \\
        --threads-read ${read_threads} \\
        --subtables ${subtables} \\
        --index ${prefix} \\
        --host ${host_fasta.join(' ')} \\
        --graft ${graft_fasta.join(' ')} \\
        --nobjects ${nobjects}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.info
    touch ${prefix}.hash
    """
}
