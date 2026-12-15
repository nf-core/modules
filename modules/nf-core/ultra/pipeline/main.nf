// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ULTRA_PIPELINE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        fasta: Path,
        gtf: Path,
        ultra_pipeline_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sam: file("*.sam"),
    )

    script:
    def args = ultra_pipeline_args ?: ''
    def prefix = output_prefix ?: id
    """
    uLTRA \\
        pipeline \\
        --t ${task.cpus} \\
        --prefix ${prefix} \\
        ${args} \\
        ${fasta} \\
        ${gtf} \\
        ${reads} \\
        ./
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.sam
    """
}
