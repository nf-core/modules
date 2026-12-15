// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOURMASH_INDEX {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        signatures: List<Path>,
        ksize: Integer,
        sourmash_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        signature_index: file("*.sbt.zip"),
    )

    script:
    def args = sourmash_index_args ?: ""
    def prefix = output_prefix ?: id
    """
    sourmash index \\
        --ksize ${ksize} \\
        ${args} \\
        '${prefix}.sbt.zip' \\
        ${signatures.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.sbt.zip"
    """
}
