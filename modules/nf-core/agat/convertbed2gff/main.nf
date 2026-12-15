// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_CONVERTBED2GFF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        agat_convertbed2gff_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("*.gff"),
    )

    script:
    def args = agat_convertbed2gff_args ?: ''
    def prefix = output_prefix ?: id
    """
    agat_convert_bed2gff.pl \\
        --bed ${bed} \\
        --output ${prefix}.gff \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.gff
    """
}
