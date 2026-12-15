// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VERIFYBAMID_VERIFYBAMID {
    tag id
    label "process_single"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        refvcf: Path,
        verifybamid_verifybamid_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log"),
        selfsm: file("*.selfSM", optional: true),
        depthsm: file("*.depthSM", optional: true),
        selfrg: file("*.selfRG", optional: true),
        depthrg: file("*.depthRG", optional: true),
        bestsm: file("*.bestSM", optional: true),
        bestrg: file("*.bestRG", optional: true),
    )

    script:
    def args = verifybamid_verifybamid_args ?: ''
    def prefix = output_prefix ?: id

    """
    verifyBamID \\
        --bam ${bam} \\
        --vcf ${refvcf} \\
        --out ${prefix} \\
        ${args} \\
        > ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.log
    touch ${prefix}.bestSM
    touch ${prefix}.bestRG
    touch ${prefix}.depthRG
    touch ${prefix}.depthSM
    touch ${prefix}.selfRG
    touch ${prefix}.selfSM
    """
}
