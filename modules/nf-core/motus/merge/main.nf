// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MOTUS_MERGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        db: Path,
        motus_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt", optional: true),
        biom: file("*.biom", optional: true),
    )

    script:
    def args = motus_merge_args ?: ''
    def prefix = output_prefix ?: id
    // upstream's input.size() on a single staged path is its size in bytes, so a single file or directory larger than 1 byte takes the -i branch
    def cmd_input = input.size() > 1 || input[0].size() > 1 ? "-i ${input.join(',')}" : input[0].isDirectory() ? "-d ${input[0]}" : "-i ${input[0]}"
    def suffix = motus_merge_args?.contains("-B") ? "biom" : "txt"
    """
    motus \\
        merge \\
        -db ${db} \\
        ${cmd_input} \\
        ${args} \\
        -o ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = motus_merge_args?.contains("-B") ? "biom" : "txt"

    """
    touch ${prefix}.${suffix}
    """
}
