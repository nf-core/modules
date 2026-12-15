// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGBIO_FASTQTOBAM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        extension: String?,
        fgbio_fastqtobam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.{bam,cram}"),
    )

    script:
    def args = fgbio_fastqtobam_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = extension ?: "bam"
    def sample_name = args.contains("--sample") ? "" : "--sample ${prefix}"
    def library_name = args.contains("--library") ? "" : "--library ${prefix}"

    def mem_gb = task.memory ? Math.max(1, task.memory.toGiga() - 1) : 8
    if (!task.memory) {
        log.info('[fgbio FastqToBam] Available memory not known - defaulting to 8GB. Specify process memory requirements to change this.')
    }

    """
    fgbio \\
        -Xmx${mem_gb}g \\
        --tmp-dir=. \\
        --async-io=true \\
        FastqToBam \\
        ${args} \\
        --input ${reads.join(' ')} \\
        --output ${prefix}.${suffix} \\
        ${sample_name} \\
        ${library_name}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = extension ?: "bam"
    """
    touch ${prefix}.${suffix}
    """
}
