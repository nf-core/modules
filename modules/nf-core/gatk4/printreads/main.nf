// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_PRINTREADS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path,
        fasta: Path,
        fai: Path,
        dict: Path,
        gatk4_printreads_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        cram: file("${prefix}.cram", optional: true),
        sam: file("${prefix}.sam", optional: true),
    )

    script:
    def args = gatk4_printreads_args ?: ''
    prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK PrintReads] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    if ("${input}" == "${prefix}.${input.extension}") {
        error("Output filename is the same as input filename. Please specify a different prefix.")
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        PrintReads \\
        ${args} \\
        --reference ${fasta} \\
        --input ${input} \\
        --read-index ${index} \\
        --output ${prefix}.${input.extension}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.${input.extension}
    touch ${prefix}.${input.extension}
    touch ${prefix}.${input.extension}
    """
}
