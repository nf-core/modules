// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_IDXSTATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        idxstats: file("*.idxstats"),
    )

    script:
    def prefix = output_prefix ?: id

    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        idxstats \\
        --threads ${task.cpus - 1} \\
        ${bam} \\
        > ${prefix}.idxstats
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.idxstats
    """
}
