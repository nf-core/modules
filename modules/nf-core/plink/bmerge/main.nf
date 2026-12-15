// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_BMERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        bed2: Path,
        bim2: Path,
        fam2: Path,
        plink_bmerge_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bed, 'input/*'
    stageAs bim, 'input/*'
    stageAs fam, 'input/*'
    stageAs bed2, 'merge/*'
    stageAs bim2, 'merge/*'
    stageAs fam2, 'merge/*'

    output:
    record(
        id: id,
        bed: file("*.bed"),
        bim: file("*.bim"),
        fam: file("*.fam"),
    )

    script:
    def args = plink_bmerge_args ?: ''
    def prefix = output_prefix ?: id
    """
    plink \\
        --bed ${bed} \\
        --bim ${bim} \\
        --fam ${fam} \\
        --bmerge ${bed2} ${bim2} ${fam2} \\
        --make-bed \\
        --threads ${task.cpus} \\
        ${args} \\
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
