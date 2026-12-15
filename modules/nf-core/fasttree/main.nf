// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTTREE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        fasttree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        phylogeny: file("*.nwk"),
        log: file("*.log"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    fasttree \\
        ${fasttree_args ?: ''} \\
        -log ${prefix}_tree.log \\
        -nt ${alignment} \\
        > ${prefix}.nwk
    """

    stub:
    def prefix = output_prefix ?: id
    """
     touch ${prefix}.nwk
     touch ${prefix}_tree.log
    """
}
