// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_ESTIMATELIBRARYCOMPLEXITY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        fasta: Path?,
        fai: Path?,
        dict: Path?,
        gatk4_estimatelibrarycomplexity_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metrics: file('*.metrics'),
    )

    script:
    def args = gatk4_estimatelibrarycomplexity_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = input.collect { bam -> "--INPUT ${bam}" }.join(" ")
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK EstimateLibraryComplexity] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        EstimateLibraryComplexity \\
        ${input_list} \\
        --OUTPUT ${prefix}.metrics \\
        ${reference} \\
        --TMP_DIR . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.metrics
    """
}
