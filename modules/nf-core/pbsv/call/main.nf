// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PBSV_CALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        svsig: Path,
        fasta: Path,
        pbsv_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def args = pbsv_call_args ?: ''
    def prefix = output_prefix ?: id
    """
    pbsv \\
        call \\
        ${args} \\
        -j ${task.cpus} \\
        ${fasta} \\
        ${svsig} \\
        ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vcf
    """
}
