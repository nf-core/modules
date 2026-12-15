// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HYPO {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sr_bam: Path,
        reads: List<Path>,
        draft: Path,
        genome_size: String,
        reads_coverage: String,
        hypo_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
    )

    script:
    def args = hypo_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo "${reads.join(' ')}" | tr " " "\\n" > sr.fofn
    hypo \\
        -r @sr.fofn \\
        -d ${draft} \\
        -b ${sr_bam} \\
        -c ${reads_coverage} \\
        -s ${genome_size} \\
        -t ${task.cpus} \\
        -o ${prefix}.fasta \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fasta
    """
}
