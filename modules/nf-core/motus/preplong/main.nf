// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOTUS_PREPLONG {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        db: Path?,
        motus_preplong_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        out: file("*.gz"),
    )

    script:
    def args = motus_preplong_args ?: ''
    def prefix = output_prefix ?: id
    def refdb = db ? "-db ${db}" : ""

    """
    motus \\
        prep_long \\
        ${args} \\
        -i ${reads} \\
        ${refdb} \\
        -t ${task.cpus} \\
        -o ${prefix}.gz \\
        2>| >(tee ${prefix}.log >&2)
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.gz
    """
}
