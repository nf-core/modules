// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARRIBA_ARRIBA {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        gtf: Path,
        blacklist: Path?,
        known_fusions: Path?,
        cytobands: Path?,
        protein_domains: Path?,
        arriba_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fusions: file("*.fusions.tsv"),
        fusions_fail: file("*.fusions.discarded.tsv"),
    )

    script:
    def args = arriba_args ?: ''
    def prefix = output_prefix ?: id

    def blacklist_arg = blacklist ? "-b ${blacklist}" : "-f blacklist"
    def known_fusions_arg = known_fusions ? "-k ${known_fusions}" : ""
    def cytobands_arg = cytobands ? "-d ${cytobands}" : ""
    def protein_domains_arg = protein_domains ? "-p ${protein_domains}" : ""

    """
    arriba \\
        -x ${bam} \\
        -a ${fasta} \\
        -g ${gtf} \\
        -o ${prefix}.fusions.tsv \\
        -O ${prefix}.fusions.discarded.tsv \\
        ${blacklist_arg} \\
        ${known_fusions_arg} \\
        ${cytobands_arg} \\
        ${protein_domains_arg} \\
        ${args}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo stub > ${prefix}.fusions.tsv
    echo stub > ${prefix}.fusions.discarded.tsv

    """
}
