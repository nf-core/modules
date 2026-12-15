// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_MERGESAMFILES {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        picard_mergesamfiles_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = picard_mergesamfiles_args ?: ''
    def prefix = output_prefix ?: id
    def bam_files = bams.toSorted()
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard MergeSamFiles] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    if (bam_files.size() > 1) {
        """
        picard \\
            -Xmx${avail_mem}M \\
            MergeSamFiles \\
            ${args} \\
            ${'--INPUT ' + bam_files.join(' --INPUT ')} \\
            --OUTPUT ${prefix}.bam
        """
    }
    else {
        """
        ln -s ${bam_files[0]} ${prefix}.bam
        """
    }

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
