// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRTOOLS_SELECT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        pairtools_select_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        selected: file("*.selected.pairs.gz"),
        unselected: file("*.unselected.pairs.gz"),
    )

    script:
    def args = pairtools_select_args ?: ''
    def prefix = output_prefix ?: id
    """
    pairtools select \\
        "${args}" \\
        -o ${prefix}.selected.pairs.gz \\
        --output-rest ${prefix}.unselected.pairs.gz \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.selected.pairs.gz
    echo "" | gzip > ${prefix}.unselected.pairs.gz
    """
}
