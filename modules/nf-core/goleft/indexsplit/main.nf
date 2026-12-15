// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GOLEFT_INDEXSPLIT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bai: Path,
        fai: Path,
        split: String,
        goleft_indexsplit_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = goleft_indexsplit_args ?: ''
    def prefix = output_prefix ?: id
    """
    goleft \\
        indexsplit \\
        ${args} \\
        -n ${split} \\
        --fai ${fai} \\
        ${bai} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.bed
    """
}
