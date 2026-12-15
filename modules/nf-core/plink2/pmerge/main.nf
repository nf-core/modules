// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_PMERGE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pgen: Path,
        pvar: Path,
        psam: Path,
        pgen2: Path,
        pvar2: Path,
        psam2: Path,
        plink2_pmerge_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs pgen, 'input/*'
    stageAs pvar, 'input/*'
    stageAs psam, 'input/*'
    stageAs pgen2, 'merge/*'
    stageAs pvar2, 'merge/*'
    stageAs psam2, 'merge/*'

    output:
    record(
        id: id,
        pgen: files("*.pgen"),
        pvar: files("*.pvar"),
        psam: files("*.psam"),
    )

    script:
    def args = plink2_pmerge_args ?: ''
    def prefix = output_prefix ?: id
    """
    plink2 \\
        --pgen ${pgen} \\
        --pvar ${pvar} \\
        --psam ${psam} \\
        --pmerge ${pgen2} ${pvar2} ${psam2} \\
        --make-pgen \\
        --threads ${task.cpus} \\
        ${args} \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pgen
    touch ${prefix}.pvar
    touch ${prefix}.psam
    """
}
