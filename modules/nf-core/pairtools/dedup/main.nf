// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_DEDUP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        pairtools_dedup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pairs: file("*.pairs.gz"),
        stat: file("*.pairs.stat"),
    )

    script:
    def args = pairtools_dedup_args ?: ''
    def prefix = output_prefix ?: id
    """
    pairtools dedup \\
        ${args} \\
        -o ${prefix}.pairs.gz \\
        --output-stats ${prefix}.pairs.stat \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.pairs.gz
    touch ${prefix}.pairs.stat
    """
}
