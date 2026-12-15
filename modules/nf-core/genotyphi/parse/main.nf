// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENOTYPHI_PARSE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        json: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    parse_typhi_mykrobe.py \\
        --jsons ${json} \\
        --prefix ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.tsv
    """
}
