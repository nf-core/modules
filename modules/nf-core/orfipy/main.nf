// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ORFIPY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        infile: Path,
        orfipy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("${prefix}/${prefix}.bed"),
    )

    script:
    def args = orfipy_args ?: ''
    prefix = output_prefix ?: id

    """
    orfipy \\
        ${infile} \\
        --outdir ${prefix} \\
        --bed ${prefix}.bed \\
        --procs ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}/
    touch ${prefix}/${prefix}.bed
    """
}
