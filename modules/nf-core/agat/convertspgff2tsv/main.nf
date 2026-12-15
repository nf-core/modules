// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_CONVERTSPGFF2TSV {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: Path,
        agat_convertspgff2tsv_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = agat_convertspgff2tsv_args ?: ''
    def prefix = output_prefix ?: id
    """
    agat_convert_sp_gff2tsv.pl \\
        --gff ${gff} \\
        --output ${prefix}.tsv \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
