// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NONPAREIL_SET {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        npos: List<Path>,
        nonpareil_set_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        png: file("*.png"),
    )

    script:
    def args = nonpareil_set_args ?: ''
    def prefix = output_prefix ?: id
    def args_cmd = args != '' ? ", ${args}" : ""
    """
    Rscript - <<EOF
    library(Nonpareil)
    png(file='${prefix}.png')
    Nonpareil.set(list.files(pattern='*.npo')${args_cmd})
    dev.off()
    EOF
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.png
    """
}
