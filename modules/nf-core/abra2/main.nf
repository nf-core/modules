// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ABRA2 {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bams: List<Path>,
        bais: Set<Path>,
        fasta: Path,
        fai: Path,
        targets: Path?,
        gtf: Path?,
        known_indels: Path?,
        abra2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: files("*.bam"),
        bai: files("*.bai", optional: true),
    )

    script:
    def args = abra2_args ?: ''
    def prefix = output_prefix ?: id
    def input_bams = bams.join(",")
    def targets_arg = targets ? "--targets ${targets}" : ""
    def gtf_arg = gtf ? "--gtf ${gtf}" : ""
    def known_indels_arg = known_indels ? "--in-vcf ${known_indels}" : ""
    def output_str = bams.collect { bam -> "${prefix}.${bam.name}" }.join(",")
    def memory_cmd = task.memory ? "export JAVA_TOOL_OPTIONS='-Xmx${task.memory.toGiga()}G'" : ""
    """
    ${memory_cmd}
    abra2 \\
        --in ${input_bams} \\
        --out ${output_str} \\
        --ref ${fasta} \\
        --threads ${task.cpus} \\
        ${targets_arg} \\
        ${gtf_arg} \\
        ${known_indels_arg} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.abra.bam
    touch ${prefix}.abra.bai
    """
}
