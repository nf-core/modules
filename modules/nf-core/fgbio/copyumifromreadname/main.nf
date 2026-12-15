// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGBIO_COPYUMIFROMREADNAME {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fgbio_copyumifromreadname_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        bai: file("*.bai"),
    )

    script:
    def args = fgbio_copyumifromreadname_args ?: ''
    def prefix = output_prefix ?: "${id}_umi_extracted"
    def mem_gb = task.memory ? Math.max(1, task.memory.toGiga() - 1) : 8
    if (!task.memory) {
        log.info('[fgbio CopyUmiFromReadName] Available memory not known - defaulting to 8GB. Specify process memory requirements to change this.')
    }
    """
    fgbio \\
        -Xmx${mem_gb}g \\
        --tmp-dir=. \\
        --async-io=true \\
        CopyUmiFromReadName \\
        ${args} \\
        --input ${bam} \\
        --output ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: "${id}_umi_extracted"
    """
    touch ${prefix}.bam
    touch ${prefix}.bai
    """
}
