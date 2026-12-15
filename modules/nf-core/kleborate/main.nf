// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KLEBORATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: List<Path>,
        kleborate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    kleborate \\
        ${kleborate_args ?: ''} \\
        --outfile ${prefix}.results.txt \\
        --assemblies ${fastas.join(' ')}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.results.txt

    """
}
