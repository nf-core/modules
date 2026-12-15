// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CRABZ_COMPRESS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        file: Path,
        crabz_compress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        archive: file("*.gz"),
    )

    script:
    def args = crabz_compress_args ?: ''
    def prefix = output_prefix ?: "${file}"
    """
    crabz \\
        ${args} \\
        -p ${task.cpus} \\
        -o ${prefix}.gz \\
        ${file}
    """

    stub:
    def prefix = output_prefix ?: "${file}"
    """
    echo "" | gzip > ${prefix}.gz
    """
}
