// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAXMLNG {
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        model: String,
        raxmlng_args: String?,
        output_prefix: String?
    )

    output:
    // either bestTree or bootstraps file is created, depending on options given
    record(
        id: id,
        phylogeny: file("*.raxml.bestTree", optional: true),
        phylogeny_bootstrapped: file("*.raxml.bootstraps", optional: true),
    )

    script:
    def args = raxmlng_args ?: ''
    def prefix = output_prefix ?: id
    // fix random seed for reproducibility if not specified in command line
    def seed = args ==~ /.*--seed.*/ ? '' : '--seed=42'
    """
    raxml-ng \\
        ${args} ${seed} \\
        --msa ${alignment} \\
        --model ${model} \\
        --threads ${task.cpus} \\
        --prefix ${prefix}
    """

    stub:
    def args = raxmlng_args ?: ''
    def prefix = output_prefix ?: id
    def touch_files = args.contains('--bootstrap') || args.contains('--bs-trees') ? "touch ${prefix}.raxml.bootstraps" : "touch ${prefix}.raxml.bestTree"
    """
    ${touch_files}
    """
}
