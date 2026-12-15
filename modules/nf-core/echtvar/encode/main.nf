// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ECHTVAR_ENCODE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        json_filters: Path,
        echtvar_encode_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        db: file("*.zip"),
    )

    script:
    def args = echtvar_encode_args ?: ''
    def prefix = output_prefix ?: id
    """
    echtvar \\
        encode \\
        ${args} \\
        ${prefix}.zip \\
        ${json_filters} \\
        ${vcf}
    """

    stub:
    def args = echtvar_encode_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.zip
    """
}
