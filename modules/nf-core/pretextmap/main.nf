// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRETEXTMAP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        fasta: Path?,
        fai: Path?,
        pretextmap_args: String?,
        samtools_view_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pretext: file("*.pretext"),
    )

    script:
    def args = pretextmap_args ?: '' // PretextMap args
    def args2 = samtools_view_args ?: '' // Samtools view args
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""
    def pairs_input = input.name.endsWith(".pairs.gz")
    def input_command = pairs_input ? "zcat ${input}" : "samtools view ${args2} ${reference} -h ${input}"
    """
    ${input_command} | PretextMap \\
        ${args} \\
        -o ${prefix}.pretext
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pretext
    """
}
