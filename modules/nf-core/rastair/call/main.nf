// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR_CALL {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        parsed_trim_OT: String,
        parsed_trim_OB: String,
        rastair_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.rastair_call.txt"),
    )

    script:
    def args = rastair_call_args ?: ''
    def prefix = output_prefix ?: id

    """
    rastair call \\
        ${args} \\
        --threads ${task.cpus} \\
        --nOT ${parsed_trim_OT} \\
        --nOB ${parsed_trim_OB} \\
        --fasta-file ${fasta} \\
        ${bam} > ${prefix}.rastair_call.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.rastair_call.txt
    """
}
