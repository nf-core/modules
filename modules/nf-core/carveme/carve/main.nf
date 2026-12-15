// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CARVEME_CARVE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        universe_file: Path?,
        mediadb: Path?,
        soft: Path?,
        hard: Path?,
        reference: Path?,
        carveme_carve_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        model: file("${prefix}.xml"),
        gene_scores: file("${prefix}_gene_scores.tsv", optional: true),
        milp_problem: file("${prefix}_milp_problem.lp", optional: true),
        milp_solution: file("${prefix}_milp_solution.tsv", optional: true),
        protein_scores: file("${prefix}_protein_scores.tsv", optional: true),
        reaction_scores: file("${prefix}_reaction_scores.tsv", optional: true),
    )

    script:
    def args = carveme_carve_args ?: ''
    prefix = output_prefix ?: id
    def universe_file_arg = universe_file ? "--universe-file ${universe_file}" : ''
    def mediadb_arg = mediadb ? "--mediadb ${mediadb}" : ''
    def soft_arg = soft ? "--soft ${soft}" : ''
    def hard_arg = hard ? "--hard ${hard}" : ''
    def reference_arg = reference ? "--reference ${reference}" : ''
    """
    carve \\
        ${fasta} \\
        --output ${prefix}.xml \\
        ${universe_file_arg} \\
        ${mediadb_arg} \\
        ${soft_arg} \\
        ${hard_arg} \\
        ${reference_arg} \\
        ${args}
    """

    stub:
    def args = carveme_carve_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "${args}"
    touch ${prefix}.xml
    [[ "${args}" == *"--debug"* ]] && touch ${prefix}_gene_scores.tsv ${prefix}_milp_problem.lp ${prefix}_milp_solution.tsv ${prefix}_protein_scores.tsv ${prefix}_reaction_scores.tsv || true
    """
}
