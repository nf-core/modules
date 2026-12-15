// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BPPSUITE_BPPML {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        tree: Path,
        parameters: Path,
        bppsuite_bppml_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        parameters: file("*.params*"),
        tree: file("*.{nwk,tree,dnd}*", optional: true),
        backup: file("*.backup*", optional: true),
        infos: file("*.infos*", optional: true),
        messages: file("*.messages*", optional: true),
        profile: file("*.profile*", optional: true),
    )

    script:
    def args = bppsuite_bppml_args ?: ''
    def prefix = output_prefix ?: id
    """
    bppml \\
        NUMBER_OF_THREADS=${task.cpus} \\
        ALIGNMENT=${alignment} \\
        TREE=${tree} \\
        DATA=${prefix} \\
        param=${parameters} \\
        ${args}
    """

    stub:
    def args = bppsuite_bppml_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.params.txt
    touch ${prefix}.ML.dnd_1
    touch ${prefix}.infos_1
    touch ${prefix}.messages
    touch ${prefix}.profile
    """
}
