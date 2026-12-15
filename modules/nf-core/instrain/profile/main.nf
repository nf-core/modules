// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process INSTRAIN_PROFILE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        genome_fasta: Path,
        genes_fasta: Path?,
        stb_file: Path?,
        instrain_profile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        profile: file("*.IS", type: 'dir'),
        snvs: file("*.IS/output/*.IS_SNVs.tsv"),
        gene_info: file("*.IS/output/*.IS_gene_info.tsv", optional: true),
        genome_info: file("*.IS/output/*.IS_genome_info.tsv"),
        linkage: file("*.IS/output/*.IS_linkage.tsv"),
        mapping_info: file("*.IS/output/*.IS_mapping_info.tsv"),
        scaffold_info: file("*.IS/output/*.IS_scaffold_info.tsv")
    )

    script:
    def args = instrain_profile_args ?: ''
    def prefix = output_prefix ?: id
    def genes_args = genes_fasta ? "-g ${genes_fasta}" : ''
    def stb_args = stb_file ? "-s ${stb_file}" : ''
    """
    inStrain \\
        profile \\
        ${bam} \\
        ${genome_fasta} \\
        -o ${prefix}.IS \\
        -p ${task.cpus} \\
        ${genes_args} \\
        ${stb_args} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}.IS/output
    touch ${prefix}.IS/output/${prefix}.IS_SNVs.tsv
    touch ${prefix}.IS/output/${prefix}.IS_gene_info.tsv
    touch ${prefix}.IS/output/${prefix}.IS_genome_info.tsv
    touch ${prefix}.IS/output/${prefix}.IS_linkage.tsv
    touch ${prefix}.IS/output/${prefix}.IS_mapping_info.tsv
    touch ${prefix}.IS/output/${prefix}.IS_scaffold_info.tsv
    """
}
