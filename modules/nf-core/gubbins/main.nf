// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GUBBINS {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        gubbins_args: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
        gff: file("*.gff"),
        vcf: file("*.vcf"),
        stats: file("*.csv"),
        phylip: file("*.phylip"),
        embl_predicted: file("*.recombination_predictions.embl"),
        embl_branch: file("*.branch_base_reconstruction.embl"),
        tree: files("*.final_tree.tre"),
        tree_labelled: file("*.node_labelled.final_tree.tre")
    )

    script:
    def args = gubbins_args ?: ''
    """
    mkdir numba_cache_dir
    export NUMBA_CACHE_DIR='./numba_cache_dir'

    run_gubbins.py \\
        --threads ${task.cpus} \\
        ${args} \\
        ${alignment}
    """

    stub:

    """
    mkdir numba_cache_dir
    export NUMBA_CACHE_DIR='./numba_cache_dir'

    touch ${alignment.baseName}.fasta
    touch ${alignment.baseName}.gff
    touch ${alignment.baseName}.vcf
    touch ${alignment.baseName}.csv
    touch ${alignment.baseName}.phylip
    touch ${alignment.baseName}.recombination_predictions.embl
    touch ${alignment.baseName}.branch_base_reconstruction.embl
    touch ${alignment.baseName}.final_tree.tre
    touch ${alignment.baseName}.node_labelled.final_tree.tre
    """
}
