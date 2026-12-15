// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FREYJA_DEMIX {
    tag id
    label 'process_low'


    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        variants: Path,
        depths: Path,
        barcodes: Path,
        lineages_meta: Path?,
        lineages_topology: Path?,
        freyja_demix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        demix: file("*.tsv"),
    )

    script:
    def args = freyja_demix_args ?: ''
    def prefix = output_prefix ?: id
    def meta_cmd = lineages_meta ? "--meta ${lineages_meta}" : ''
    def lineage_cmd = lineages_topology ? "--lineageyml ${lineages_topology}" : ''
    """
    freyja \\
        demix \\
        ${args} \\
        --output ${prefix}.tsv \\
        --barcodes ${barcodes} \\
        ${lineage_cmd} \\
        ${meta_cmd} \\
        ${variants} \\
        ${depths}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv

    """
}
