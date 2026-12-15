// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_COMPOSESTRTABLEFILE {
    tag "${fasta}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fasta_fai: Path,
        dict: Path,
        gatk4_composestrtablefile_args: String?
    )

    output:
    record(
        id: id,
        str_table: file("*.zip"),
    )

    script:
    def args = gatk4_composestrtablefile_args ?: ''

    def avail_mem = 6144
    if (!task.memory) {
        log.info('[GATK ComposeSTRTableFile] Available memory not known - defaulting to 6GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        ComposeSTRTableFile \\
        --reference ${fasta} \\
        --output ${fasta.baseName}.zip \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    """
    touch ${fasta.baseName}.zip
    """
}
