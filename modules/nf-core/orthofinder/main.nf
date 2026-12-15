// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ORTHOFINDER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: List<Path>,
        prior_run: Path?,
        orthofinder_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fastas, 'input/'

    output:
    record(
        id: id,
        orthofinder: file(results_dir, type: 'dir'),
        working: file("${results_dir}/WorkingDirectory", type: 'dir'),
        single_copy_seqs: file("${results_dir}/Single_Copy_Orthologue_Sequences/", type: 'dir', optional: true),
        orthogroups: file("${results_dir}/Orthogroups/Orthogroups.tsv"),
        sptree: file("${results_dir}/Species_Tree/SpeciesTree_rooted_node_labels.txt"),
    )

    script:
    def args = orthofinder_args ?: ''
    prefix = output_prefix ?: id
    def include_command = prior_run ? "-b ${prior_run}" : ''
    results_dir = prior_run ? "${prior_run}/OrthoFinder/Results_${prefix}" : "input/OrthoFinder/Results_${prefix}"

    """
    orthofinder \\
        -t ${task.cpus} \\
        -a ${task.cpus} \\
        -f input \\
        -n ${prefix} \\
        ${include_command} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    results_dir = prior_run ? "${prior_run}/OrthoFinder/Results_${prefix}" : "input/OrthoFinder/Results_${prefix}"

    """
    mkdir -p    ${results_dir}/Comparative_Genomics_Statistics
    mkdir       ${results_dir}/Gene_Duplication_Events
    mkdir       ${results_dir}/Gene_Trees
    mkdir       ${results_dir}/Orthogroup_Sequences
    mkdir       ${results_dir}/Orthogroups
    touch       ${results_dir}/Orthogroups/Orthogroups.tsv
    mkdir       ${results_dir}/Orthologues
    mkdir       ${results_dir}/Phylogenetic_Hierarchical_Orthogroups
    mkdir       ${results_dir}/Phylogenetically_Misplaced_Genes
    mkdir       ${results_dir}/Putative_Xenologs
    mkdir       ${results_dir}/Resolved_Gene_Trees
    mkdir       ${results_dir}/Single_Copy_Orthologue_Sequences
    mkdir       ${results_dir}/Species_Tree
    touch       ${results_dir}/Species_Tree/SpeciesTree_rooted_node_labels.txt
    mkdir       ${results_dir}/WorkingDirectory
    touch       ${results_dir}/Log.txt
    """
}
