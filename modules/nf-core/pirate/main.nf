// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PIRATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gff: List<Path>,
        pirate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: files("${prefix}_results/*"),
        aln: file("${prefix}_results/core_alignment.fasta", optional: true),
    )

    script:
    def args = pirate_args ?: ''
    prefix = output_prefix ?: id
    """
    # Rename .gff3 to .gff if needed
    find -regex .*\\.gff3\$ | sed 's/3\$//' | xargs -I {} mv {}3 {}

    # Run pirate on all .gff in input directory
    PIRATE \\
        ${args} \\
        --threads ${task.cpus} \\
        --input ./ \\
        --output ${prefix}_results/
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}_results
    touch ${prefix}_results/PIRATE.gene_families{,.ordered}.tsv
    touch ${prefix}_results/PIRATE.{genomes_per_allele,unique_alleles}.tsv
    touch ${prefix}_results/PIRATE.log
    touch ${prefix}_results/PIRATE.pangenome_summary.txt
    touch ${prefix}_results/binary_presence_absence.{fasta,nwk}
    touch ${prefix}_results/cluster_alleles.tab
    touch ${prefix}_results/co-ords
    touch ${prefix}_results/genome2loci.tab
    touch ${prefix}_results/genome_list.txt
    touch ${prefix}_results/link_clusters.log
    touch ${prefix}_results/loci_list.tab
    touch ${prefix}_results/loci_paralog_categories.tab
    touch ${prefix}_results/modified_gffs
    touch ${prefix}_results/pan_sequences.fasta
    touch ${prefix}_results/pangenome.{connected_blocks,order,reversed,syntenic_blocks}.tsv
    touch ${prefix}_results/pangenome.{edges,gfa,temp}
    touch ${prefix}_results/pangenome_iterations
    touch ${prefix}_results/pangenome_log.txt
    touch ${prefix}_results/paralog_clusters.tab
    touch ${prefix}_results/representative_sequences.{faa,ffn}
    touch ${prefix}_results/split_groups.log
    """
}
