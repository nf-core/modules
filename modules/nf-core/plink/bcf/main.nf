// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_BCF {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bcf: Path,
        plink_bcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed", optional: true),
        bim: file("*.bim", optional: true),
        fam: file("*.fam", optional: true),
    )

    script:
    def args = plink_bcf_args ?: ''
    def prefix = output_prefix ?: id

    """
    plink \\
        --bcf ${bcf} \\
        ${args} \\
        --threads ${task.cpus} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bed
    touch ${prefix}.bim
    touch ${prefix}.fam
    """
}
