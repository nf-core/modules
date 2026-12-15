// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLER_BALANCE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cool: Path,
        resolution: String?,
        cooler_balance_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cool: file("${prefix}.${extension}"),
    )

    script:
    def args = cooler_balance_args ?: ''
    prefix = output_prefix ?: id
    def suffix = resolution ? "::/resolutions/${resolution}" : ""
    extension = cool.extension
    if ("${cool}" == "${prefix}.${extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    cp ${cool} ${prefix}.${extension}

    cooler balance \\
        ${args} \\
        -p ${task.cpus} \\
        ${prefix}.${extension}${suffix}
    """

    stub:
    prefix = output_prefix ?: id
    def suffix = resolution ? "::/resolutions/${resolution}" : ""
    extension = cool.extension
    def creation_cmd = suffix.endsWith(".gz") ? "echo '' | gzip -c >" : "touch"
    """
    ${creation_cmd} ${prefix}.${extension}${suffix}
    """
}
