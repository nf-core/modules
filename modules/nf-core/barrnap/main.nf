// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BARRNAP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        dbname: String?,
        barrnap_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gff: file("*.gff"),
    )

    script:
    def args = barrnap_args ?: ''
    def prefix = output_prefix ?: id
    def db = dbname ? dbname : 'bac'
    def input = fasta.name ==~ /.*\.gz/ ? fasta.baseName : "${fasta}"
    def gunzip = fasta.name ==~ /.*\.gz/ ? "gunzip -c ${fasta} > ${input}" : ""

    """
    ${gunzip}

    barrnap \\
        ${args} \\
        --threads ${task.cpus} \\
        --kingdom ${db} \\
        ${input} \\
        > ${prefix}_${db}.gff

    """

    stub:
    def prefix = output_prefix ?: id
    def db = dbname ? dbname : 'bac'
    """
    touch ${prefix}_${db}.gff
    """
}
