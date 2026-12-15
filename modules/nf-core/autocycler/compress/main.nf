// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AUTOCYCLER_COMPRESS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        assemblies: Set<Path>,
        autocycler_compress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gfa: file("compress/${prefix}/*.gfa"),
        stats: file("compress/${prefix}/*.yaml"),
    )

    script:
    def args = autocycler_compress_args ?: ''
    prefix = output_prefix ?: id
    """
    autocycler compress \\
        ${args} \\
        -t ${task.cpus} \\
        -i . \\
        -a compress/${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p compress/${prefix}
    touch compress/${prefix}/input_assemblies.gfa
    touch compress/${prefix}/input_assemblies.yaml
    """
}
