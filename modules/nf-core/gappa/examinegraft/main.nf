// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPPA_EXAMINEGRAFT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        jplace: Path,
        gappa_examinegraft_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        newick: file("*.newick"),
    )

    script:
    def args = gappa_examinegraft_args ?: ''
    def prefix = output_prefix ?: id
    """
    gappa \\
        examine \\
        graft \\
        ${args} \\
        --threads ${task.cpus} \\
        --file-prefix ${prefix}. \\
        --jplace-path ${jplace}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.newick
    """
}
