// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAXMLNG_EVALUATE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        tree: Path,
        model: String,
        raxmlng_evaluate_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs tree, 'input_tree.nwk'

    output:
    record(
        id: id,
        phylogeny: file("*.raxml.bestTree"),
        best_model: file("*.raxml.bestModel"),
        log: file("*.raxml.log"),
    )

    script:
    def args = raxmlng_evaluate_args ?: ''
    def prefix = output_prefix ?: id
    // fix random seed for reproducibility if not specified in command line
    def seed = args ==~ /.*--seed.*/ ? '' : '--seed=42'
    """
    raxml-ng \\
        --evaluate \\
        ${args} ${seed} \\
        --msa ${alignment} \\
        --tree ${tree} \\
        --model ${model} \\
        --threads ${task.cpus} \\
        --prefix ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.raxml.bestTree
    touch ${prefix}.raxml.bestModel
    touch ${prefix}.raxml.log
    """
}
