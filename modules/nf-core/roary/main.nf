// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ROARY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: List<Path>,
        roary_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${prefix}/*"),
        aln: file("${prefix}/*.aln", optional: true),
    )

    script:
    def args = roary_args ?: ''
    prefix = output_prefix ?: id
    """
    roary \\
        ${args} \\
        -p ${task.cpus} \\
        -f ${prefix} \\
        ${gff.join(' ')}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/core_gene_alignment.aln
    touch ${prefix}/gene_presence_absence.csv
    touch ${prefix}/gene_presence_absence.Rtab
    touch ${prefix}/accessory_binary_genes.fa
    touch ${prefix}/pan_genome_reference.fa
    touch ${prefix}/summary_statistics.txt
    """
}
