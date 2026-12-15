// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAXMLNG_SEARCH {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        model: String,
        tree: Path?,
        tree_constraint: Path?,
        partitions: Path?,
        site_weights: Path?,
        raxmlng_search_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        phylogeny: file("*.raxml.bestTree"),
        best_model: file("*.raxml.bestModel"),
        ml_trees: file("*.raxml.mlTrees", optional: true),
        start_tree: file("*.raxml.startTree", optional: true),
        log: file("*.raxml.log"),
    )

    script:
    def args = raxmlng_search_args ?: ''
    def prefix = output_prefix ?: id
    // fix random seed for reproducibility if not specified in command line
    def seed = (args ==~ /.*--seed.*/) ? '' : " --seed=42"
    def tree_arg = tree ? "--tree ${tree}" : ''
    def tree_constraint_arg = tree_constraint ? "--tree-constraint ${tree_constraint}" : ''
    // a partitions/model-definition file takes the place of a literal model string;
    // --model only ever takes one or the other, never both
    def model_arg = partitions ? "--model ${partitions}" : "--model ${model}"
    def site_weights_arg = site_weights ? "--site-weights ${site_weights}" : ''
    """
    raxml-ng \\
        --search \\
        ${args}${seed} \\
        --msa ${alignment} \\
        ${model_arg} \\
        ${tree_arg} \\
        ${tree_constraint_arg} \\
        ${site_weights_arg} \\
        --threads ${task.cpus} \\
        --prefix ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.raxml.bestTree
    touch ${prefix}.raxml.bestModel
    touch ${prefix}.raxml.mlTrees
    touch ${prefix}.raxml.startTree
    touch ${prefix}.raxml.log
    """
}
