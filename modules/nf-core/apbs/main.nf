// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process APBS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        apbs_input: Path,
        pqr: Set<Path>,
        apbs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dx: files("*.dx", optional: true),
        mc: file("io.mc"),
        log: file("${prefix}.log"),
    )

    script:
    def args = apbs_args ?: ''
    prefix = output_prefix ?: id
    """
    apbs \\
        ${args} \\
        ${apbs_input} \\
        2>&1 | tee ${prefix}.log
    """

    stub:
    def args = apbs_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.dx
    touch ${prefix}.log
    touch io.mc
    """
}
