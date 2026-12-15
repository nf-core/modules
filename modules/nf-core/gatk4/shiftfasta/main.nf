// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_SHIFTFASTA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fasta_fai: Path,
        dict: Path?,
        gatk4_shiftfasta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        shift_fa: file("*_shift.fasta"),
        shift_fai: file("*_shift.fasta.fai"),
        shift_back_chain: file("*_shift.back_chain"),
        dict: file("*_shift.dict", optional: true),
        intervals: files("*.intervals", optional: true),
        shift_intervals: file("*.shifted.intervals", optional: true),
    )

    script:
    def args = gatk4_shiftfasta_args ?: ''
    def prefix = output_prefix ?: id
    def seq_dict = dict ? "--sequence-dictionary ${dict}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK ShiftFasta] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        ShiftFasta \\
        --reference ${fasta} \\
        --output ${prefix}_shift.fasta \\
        --shift-back-output ${prefix}_shift.back_chain \\
        ${args} \\
        ${seq_dict} \\
        --tmp-dir .
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.intervals
    touch ${prefix}_shift.back_chain
    touch ${prefix}_shift.dict
    touch ${prefix}.shifted.intervals
    touch ${prefix}_shift.fasta
    touch ${prefix}_shift.fasta.fai
    """
}
