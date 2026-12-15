// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK_HOMOZYG {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        bim: Path,
        fam: Path,
        plink_homozyg_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hom: file("*.hom"),
        hom_indiv: file("*.hom.indiv"),
        hom_summary: file("*.hom.summary"),
        log: file("*.log"),
    )

    script:
    def args = plink_homozyg_args ?: ''
    def prefix = output_prefix ?: id
    """
    plink \\
        --homozyg \\
        --bed ${bed} \\
        --bim ${bim} \\
        --fam ${fam} \\
        ${args} \\
        --threads ${task.cpus} \\
        --out ${prefix}_ROH
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_ROH.hom ${prefix}_ROH.hom.indiv ${prefix}_ROH.hom.summary ${prefix}_ROH.log
    """
}
