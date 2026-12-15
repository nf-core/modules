// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MUSCLE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        muscle_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        aligned_fasta: file("*.afa", optional: true),
        phyi: file("*.phyi", optional: true),
        phys: file("*.phys", optional: true),
        clustalw: file("*.clw", optional: true),
        html: file("*.html", optional: true),
        msf: file("*.msf", optional: true),
        tree: file("*.tree", optional: true),
        log: file("*.log"),
    )

    script:
    def args = muscle_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_out = args.contains('-fasta') ? "-fastaout ${prefix}_muscle_msa.afa" : ''
    def clw_out = args.contains('-clw') ? "-clwout ${prefix}_muscle_msa.clw" : ''
    def msf_out = args.contains('-msf') ? "-msfout ${prefix}_muscle_msa.msf" : ''
    def phys_out = args.contains('-phys') ? "-physout ${prefix}_muscle_msa.phys" : ''
    def phyi_out = args.contains('-phyi') ? "-phyiout ${prefix}_muscle_msa.phyi" : ''
    def html_out = args.contains('-html') ? "-htmlout ${prefix}_muscle_msa.html" : ''
    def tree_out = args.contains('-maketree') ? "-out ${prefix}_muscle_msa.tree" : ''
    """
    muscle \\
        ${args} \\
        -in ${fasta} \\
        ${fasta_out} \\
        ${clw_out} \\
        ${msf_out} \\
        ${phys_out} \\
        ${phyi_out} \\
        ${html_out} \\
        ${tree_out} \\
        -loga muscle_msa.log
    """

    stub:
    def args = muscle_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_out = args.contains('-fasta') ? "touch ${prefix}_muscle_msa.afa" : ''
    def clw_out = args.contains('-clw') ? "touch ${prefix}_muscle_msa.clw" : ''
    def msf_out = args.contains('-msf') ? "touch ${prefix}_muscle_msa.msf" : ''
    def phys_out = args.contains('-phys') ? "touch ${prefix}_muscle_msa.phys" : ''
    def phyi_out = args.contains('-phyi') ? "touch ${prefix}_muscle_msa.phyi" : ''
    def html_out = args.contains('-html') ? "touch ${prefix}_muscle_msa.html" : ''
    def tree_out = args.contains('-maketree') ? "touch ${prefix}_muscle_msa.tree" : ''
    """
    ${fasta_out}
    ${clw_out}
    ${msf_out}
    ${phys_out}
    ${phyi_out}
    ${html_out}
    ${tree_out}
    touch muscle_msa.log
    """
}
