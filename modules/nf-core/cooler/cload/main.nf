// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLER_CLOAD {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contacts: Path,
        index: Path?,
        chromsizes: Path,
        mode: String,
        cool_bin: String,
        cooler_cload_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cool: file("*.cool"),
    )

    script:
    def args = cooler_cload_args ?: ''
    def prefix = output_prefix ?: id
    def nproc = mode in ["pairix", "tabix"] ? "--nproc ${task.cpus}" : ""
    """
    cooler cload ${mode} \\
        ${args} \\
        ${nproc} \\
        ${chromsizes}:${cool_bin} \\
        ${contacts} \\
        ${prefix}.cool
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.cool
    """
}
