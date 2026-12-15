// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MODKIT_REPAIR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        before_trim: Path,
        after_trim: Path,
        modkit_repair_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        log: file("*.log"),
    )

    script:
    def args = modkit_repair_args ?: ''
    def prefix = output_prefix ?: id
    if ("${before_trim}" == "${prefix}.bam" || "${after_trim}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    modkit \\
        repair \\
        ${args} \\
        --threads ${task.cpus} \\
        --donor-bam ${before_trim} \\
        --acceptor-bam ${after_trim} \\
        --output-bam ${prefix}.bam \\
        --log-filepath ./${prefix}.log
    """

    stub:
    def args = modkit_repair_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.bam
    touch ${prefix}.log
    """
}
