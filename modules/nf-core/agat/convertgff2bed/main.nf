// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_CONVERTGFF2BED {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: Path,
        agat_convertgff2bed_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = agat_convertgff2bed_args ?: ''
    def prefix = output_prefix ?: id
    """
    agat_convert_sp_gff2bed.pl \\
        --gff ${gff} \\
        -o ${prefix}.bed \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    """
}
