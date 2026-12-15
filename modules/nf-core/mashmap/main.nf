// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MASHMAP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        reference: Path,
        mashmap_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        paf: file("*.paf"),
    )

    script:
    def args = mashmap_args ?: ''
    def prefix = output_prefix ?: id
    """
    mashmap -q ${fasta} \\
        -r ${reference} \\
        -t ${task.cpus} \\
        -o ${prefix}.paf \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.paf
    """
}
