// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HACKGAP_COUNT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        hackgap_count_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hash: file("*.hash"),
        info: file("*.info"),
    )

    script:
    def args = hackgap_count_args ?: ''
    def prefix = output_prefix ?: id
    def cpus = task.cpus

    def min_subtables = [cpus.intdiv(2) - 1, cpus - 3, 19].min()
    def subtables = min_subtables > 1 ? min_subtables : 1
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
    hackgap count \\
        ${args} \\
        --threads-split ${split_threads} \\
        --threads-read ${read_threads} \\
        --subtables ${subtables} \\
        --files ${reads.join(' ')} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.hash
    touch ${prefix}.info
    """
}
