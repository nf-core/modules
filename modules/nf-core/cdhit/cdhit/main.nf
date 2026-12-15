// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CDHIT_CDHIT {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequences: Path,
        cdhit_cdhit_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
        clusters: file("*.clstr"),
    )

    script:
    def args = cdhit_cdhit_args ?: ''
    def prefix = output_prefix ?: id
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[cd-hit] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    cd-hit \\
        ${args} \\
        -i ${sequences} \\
        -o ${prefix}.fasta \\
        -M ${avail_mem} \\
        -T ${task.cpus}
    """

    stub:
    def args = cdhit_cdhit_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo "${args}"
    touch ${prefix}.fasta
    touch ${prefix}.fasta.clstr
    """
}
