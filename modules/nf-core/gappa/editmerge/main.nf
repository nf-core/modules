// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPPA_EDITMERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        jplace: Path,
        gappa_editmerge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        jplace: file("*.merge.jplace*"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    gappa \\
        edit \\
        merge \\
        ${gappa_editmerge_args ?: ''} \\
        --threads ${task.cpus} \\
        --file-prefix ${prefix}. \\
        --jplace-path ${jplace}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.merge.jplace
    """
}
