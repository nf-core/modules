// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_ACCESS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        exclude_bed: Set<Path>,
        cnvkit_access_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def prefix = output_prefix ?: id
    def exclude_cmd = exclude_bed.collect { bed_file -> "-x ${bed_file}" }.join(" ")
    """
    cnvkit.py \\
        access \\
        ${fasta} \\
        ${exclude_cmd} \\
        ${cnvkit_access_args ?: ''} \\
        --output ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
