// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_FLIP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sam: Path,
        chromsizes: Path,
        pairtools_flip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        flip: file("*.flip.gz"),
    )

    script:
    def args = pairtools_flip_args ?: ''
    def prefix = output_prefix ?: id
    """
    pairtools \\
        flip \\
        -c ${chromsizes} \\
        ${args} \\
        -o ${prefix}.flip.gz \\
        ${sam}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.flip.gz
    """
}
