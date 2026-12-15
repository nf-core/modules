// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_SPADDINTRONS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: Path,
        config: Path?,
        agat_spaddintrons_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file(outputs),
    )

    script:
    def args = agat_spaddintrons_args ?: ''
    def prefix = output_prefix ?: id
    def config_param = config ? "--config ${config}" : ""
    outputs = "${prefix}.intron.gff"
    """
    agat_sp_add_introns.pl \\
        --gff ${gff} \\
        ${config_param} \\
        --out ${outputs} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    outputs = "${prefix}.intron.gff"
    """
    touch ${outputs}
    """
}
