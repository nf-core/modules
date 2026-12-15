// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMBAMBA_MARKDUP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        sambamba_markdup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        bai: file("*.bai", optional: true),
    )

    script:
    def args = sambamba_markdup_args ?: ''
    def prefix = output_prefix ?: id

    """
    sambamba \\
        markdup \\
        ${args} \\
        -t ${task.cpus} \\
        --tmpdir ./ \\
        ${bam} \\
        ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
