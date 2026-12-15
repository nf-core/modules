// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LAST_LASTDB {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        last_lastdb_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("lastdb", type: 'dir'),
    )

    script:
    def args = last_lastdb_args ?: ''
    def prefix = output_prefix ?: id
    """
    mkdir lastdb
    lastdb \\
        ${args} \\
        -P ${task.cpus} \\
        lastdb/${prefix} \\
        ${fastx}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir lastdb
    touch lastdb/${prefix}.bck
    touch lastdb/${prefix}.des
    touch lastdb/${prefix}.prj
    touch lastdb/${prefix}.sds
    touch lastdb/${prefix}.ssp
    touch lastdb/${prefix}.suf
    touch lastdb/${prefix}.tis

    """
}
