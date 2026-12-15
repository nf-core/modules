// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONIFER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        kraken_result: Path,
        kraken_taxon_db: Path,
        conifer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        score: file("*.score"),
    )

    script:
    def args = conifer_args ?: ''
    def prefix = output_prefix ?: id
    """
    conifer \\
        ${args} \\
        --input ${kraken_result} \\
        --db ${kraken_taxon_db} > ${prefix}.score
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.score
    """
}
