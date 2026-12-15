// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLEANIFIER_INDEX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reference: Path,
        n_objects: Integer,
        cleanifier_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("*.{filter,hash}"),
        info: file("*.info"),
    )

    script:
    def args = cleanifier_index_args ?: ''
    def prefix = output_prefix ?: id

    def cpus_quarter = task.cpus.intdiv(4)
    def threads_read = cpus_quarter > 1 ? cpus_quarter : 1
    def threads_split = task.cpus - threads_read > 1 ? task.cpus - threads_read : 1
    """
    cleanifier index \\
        --index ${prefix} \\
        --files ${reference} \\
        -n ${n_objects} \\
        --threads-read ${threads_read} \\
        --threads-split ${threads_split} \\
        ${args}
    """

    stub:
    def args = cleanifier_index_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("--exact") ? "hash" : "filter"
    """
    touch ${prefix}.${suffix}
    touch ${prefix}.info
    """
}
