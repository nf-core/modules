// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_HMMPRESS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hmmfile: Path,
        hmmer_hmmpress_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        compressed_db: files("*.h3?"),
    )

    script:
    def args = hmmer_hmmpress_args ?: ''
    """
    hmmpress \\
        ${args} \\
        ${hmmfile}
    """

    stub:
    def prefix = output_prefix ?: "stub"
    """
    touch ${prefix}.h3m
    touch ${prefix}.h3i
    touch ${prefix}.h3f
    touch ${prefix}.h3p
    """
}
