// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_SPKEEPLONGESTISOFORM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gxf: Path,
        config: Path?,
        agat_spkeeplongestisoform_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file(output),
    )

    script:
    def prefix = output_prefix ?: id
    def config_param = config ? "--config ${config}" : ""
    output = "${prefix}.longest.gff"
    """
    agat_sp_keep_longest_isoform.pl \\
        --gff ${gxf} \\
        --cpu ${task.cpus} \\
        ${config_param} \\
        --out ${output} \\
        ${agat_spkeeplongestisoform_args ?: ''}
    """

    stub:
    def prefix = output_prefix ?: id
    output = "${prefix}.longest.gff"
    """
    touch ${output}
    """
}
