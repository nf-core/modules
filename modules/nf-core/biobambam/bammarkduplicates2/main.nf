// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIOBAMBAM_BAMMARKDUPLICATES2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        biobambam_bammarkduplicates2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        metrics: file("*.metrics.txt"),
    )

    script:
    def args = biobambam_bammarkduplicates2_args ?: ''
    def prefix = output_prefix ?: id
    """
    bammarkduplicates2 \\
        ${args} \\
        I=${bam} \\
        O=${prefix}.bam \\
        M=${prefix}.metrics.txt \\
        tmpfile=${prefix} \\
        markthreads=${task.cpus}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.metrics.txt
    """
}
