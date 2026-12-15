// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_GENOME {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        plink_genome_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genome: file("*.genome"),
    )

    script:
    def args = plink_genome_args ?: ''
    def prefix = output_prefix ?: id
    """
    plink \\
        --bed ${bed} \\
        --bim ${bim} \\
        --fam ${fam} \\
        --genome \\
        ${args} \\
        --threads ${task.cpus} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.genome
    """
}
