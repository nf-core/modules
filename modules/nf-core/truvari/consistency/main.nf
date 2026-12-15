// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRUVARI_CONSISTENCY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        truvari_consistency_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        consistency: file("*.{txt,json}"),
    )

    script:
    def args = truvari_consistency_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("-j") ? "json" : "txt"

    """
    truvari \\
        consistency \\
        ${args} \\
        ${vcfs.join(' ')} > ${prefix}.${extension}

    """

    stub:
    def args = truvari_consistency_args ?: ''
    def prefix = output_prefix ?: id
    def extension = args.contains("-j") ? "json" : "txt"

    """
    touch ${prefix}.${extension}
    """
}
