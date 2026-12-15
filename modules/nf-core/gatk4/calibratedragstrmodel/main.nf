// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_CALIBRATEDRAGSTRMODEL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bam_index: Path,
        fasta: Path,
        fasta_fai: Path,
        dict: Path,
        strtablefile: Path,
        gatk4_calibratedragstrmodel_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dragstr_model: file("*.txt")
    )

    script:
    def args = gatk4_calibratedragstrmodel_args ?: ''
    def prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK CalibrateDragstrModel] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CalibrateDragstrModel \\
        --input ${bam} \\
        --output ${prefix}.txt \\
        --reference ${fasta} \\
        --str-table-path ${strtablefile} \\
        --threads ${task.cpus} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.txt
    """
}
