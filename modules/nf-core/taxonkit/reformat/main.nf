// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TAXONKIT_REFORMAT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        taxdb: Path,
        taxonkit_reformat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.reformat.tsv"),
    )

    script:
    def args = taxonkit_reformat_args ?: ''
    prefix = output_prefix ?: id
    """
    taxonkit \\
        reformat \\
        ${args} \\
        --data-dir "${taxdb}" \\
        --threads ${task.cpus} \\
        --out-file "${prefix}.reformat.tsv" \\
        "${input}"
    """

    stub:
    def args = taxonkit_reformat_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "${args}"
    touch "${prefix}.reformat.tsv"
    """
}
