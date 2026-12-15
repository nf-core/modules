// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_EXTRACT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        variants: Path,
        plink_extract_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
        bim: file("*.bim"),
        fam: file("*.fam"),
    )

    script:
    def args = plink_extract_args ?: ''
    def prefix = output_prefix ?: id
    if ("${bed}" == "${prefix}.bed") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    plink \\
        --bfile ${id} \\
        ${args} \\
        --extract ${variants} \\
        --threads ${task.cpus} \\
        --make-bed \\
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
