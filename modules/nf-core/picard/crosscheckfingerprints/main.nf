// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_CROSSCHECKFINGERPRINTS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input1: List<Path>,
        input1_index: List<Path>,
        input2: List<Path>,
        input2_index: List<Path>,
        haplotype_map: Path,
        fasta: Path?,
        picard_crosscheckfingerprints_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        crosscheck_metrics: file("*.crosscheck_metrics.txt"),
    )

    script:
    def args = picard_crosscheckfingerprints_args ?: ''
    def prefix = output_prefix ?: id

    def input1_cmd = input1.collect { f1 -> "--INPUT ${f1}" }.join(' ')
    def input2_cmd = input2.collect { f2 -> "--SECOND_INPUT ${f2}" }.join(' ')
    def reference_cmd = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard CrosscheckFingerprints] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        CrosscheckFingerprints \\
        ${input1_cmd} \\
        ${input2_cmd} \\
        ${reference_cmd} \\
        --HAPLOTYPE_MAP ${haplotype_map} \\
        --OUTPUT ${prefix}.crosscheck_metrics.txt \\
        --NUM_THREADS ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.crosscheck_metrics.txt
    """
}
