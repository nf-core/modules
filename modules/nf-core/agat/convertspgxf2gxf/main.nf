// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_CONVERTSPGXF2GXF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gxf: Path,
        agat_convertspgxf2gxf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output_gff: file("*.agat.gff"),
    )

    script:
    def args = agat_convertspgxf2gxf_args ?: ''
    def prefix = output_prefix ?: id
    """
    agat_convert_sp_gxf2gxf.pl \\
        --gxf ${gxf} \\
        --output ${prefix}.agat.gff \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.agat.gff
    """
}
