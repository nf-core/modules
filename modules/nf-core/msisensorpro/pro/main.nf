// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MSISENSORPRO_PRO {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        list: Path,
        fasta: Path,
        fai: Path,
        msisensorpro_pro_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary_msi: file(prefix),
        all_msi: file("${prefix}_all"),
        dis_msi: file("${prefix}_dis"),
        unstable_msi: file("${prefix}_unstable"),
    )

    script:
    def args = msisensorpro_pro_args ?: ''
    prefix = output_prefix ?: id
    """
    msisensor-pro \\
        pro \\
        -d ${list} \\
        -t ${input} \\
        -g ${fasta} \\
        -o ${prefix} \\
        -b ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix} ${prefix}_all ${prefix}_dis ${prefix}_unstable
    """
}
