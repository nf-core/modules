// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARCANE_INDEX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reference: Path,
        genes: Path,
        n_objects: String,
        arcane_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("*.hash"),
        info: file("*.info"),
    )

    script:
    def args = arcane_index_args ?: ''
    def prefix = output_prefix ?: id

    def cpus = task.cpus

    // The presented thread allocation behavior is taken from the tools source code
    // https://gitlab.com/rahmannlab/arcane/-/blob/main/arcane/arcane/arcane_index_colors.py?ref_type=heads
    def subtables_min = [cpus.intdiv(2) - 1, cpus - 3, 19].min()
    def subtables = subtables_min > 1 ? subtables_min : 1
    if ((subtables % 2) == 0) {
        subtables += 1
    }

    def read_threads = (subtables + 9).intdiv(10)

    def split_threads = 2 * read_threads

    if ((subtables + read_threads + split_threads) >= cpus) {
        read_threads = 1
        split_threads = 2
    }
    """
    arcane index \\
        --threads-split ${split_threads} \\
        --threads-read ${read_threads} \\
        --subtables ${subtables} \\
        --index ${prefix} \\
        --ref ${reference} \\
        --nobjects ${n_objects} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.hash
    touch ${prefix}.info
    """
}
