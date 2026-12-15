// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FOLDCOMP_COMPRESS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pdb: Path,
        foldcomp_compress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fcz: files("*fcz"),
    )

    script:
    def args = foldcomp_compress_args ?: ''
    prefix = output_prefix ?: id
    def ext = pdb.isDirectory() ? "_fcz" : ".fcz"
    """
    foldcomp \\
        compress \\
        -t ${task.cpus} \\
        ${pdb} \\
        ${prefix}${ext} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.fcz
    """
}
