// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOCODE_GTFUPDATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gtf: Path,
        ribocode_gtfupdate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gtf: file("*.gtf"),
    )

    script:
    def args = ribocode_gtfupdate_args ?: ''
    def prefix = output_prefix ?: id

    """
    GTFupdate \\
        ${gtf} \\
        ${args} \\
        > ${prefix}_updated.gtf
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}_updated.gtf
    """
}
