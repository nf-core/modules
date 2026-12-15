// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process UMITOOLS_PREPAREFORRSEM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path?,
        umitools_prepareforrsem_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        log: file("*.log"),
    )

    script:
    def args = umitools_prepareforrsem_args ?: ''
    def prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    umi_tools prepare-for-rsem \\
        --stdin=${bam} \\
        --stdout=${prefix}.bam \\
        --log=${prefix}.prepare_for_rsem.log \\
        ${args}
    """

    stub:
    """
    touch ${id}.bam
    touch ${id}.log
    """
}
