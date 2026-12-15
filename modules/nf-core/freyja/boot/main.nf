// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FREYJA_BOOT {
    tag id
    label 'process_high'


    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        variants: Path,
        depths: Path,
        barcodes: Path,
        lineages_meta: Path?,
        lineages_topology: Path?,
        repeats: String,
        freyja_boot_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        lineages: file("*lineages.csv"),
        summarized: file("*summarized.csv"),
    )

    script:
    def args = freyja_boot_args ?: ''
    def prefix = output_prefix ?: id
    def meta_cmd = lineages_meta ? "--meta ${lineages_meta}" : ''
    def lineage_cmd = lineages_topology ? "--lineageyml ${lineages_topology}" : ''
    """
    freyja \\
        boot \\
        ${args} \\
        --nt ${task.cpus} \\
        --nb ${repeats} \\
        --output_base ${prefix} \\
        --barcodes ${barcodes} \\
        ${meta_cmd} \\
        ${lineage_cmd} \\
        ${variants} \\
        ${depths}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_lineages.csv
    touch ${prefix}_summarized.csv

    """
}
