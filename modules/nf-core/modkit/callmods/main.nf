// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MODKIT_CALLMODS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        modkit_callmods_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        log: file("*.log"),
    )

    script:
    def args = modkit_callmods_args ?: ''
    def prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    modkit \\
        call-mods \\
        ${args} \\
        ${bam} \\
        ${prefix}.bam \\
        --threads ${task.cpus} \\
        --log-filepath ./${prefix}.log
    """

    stub:
    def args = modkit_callmods_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}.bam
    touch ${prefix}.log
    """
}
