// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process RAXMLNG_EVALUATE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3f/3f55c2bf0706750e87d0fe6c1ed4d0e94a03593972a080d2b9eb275109d15794/data'
        : 'community.wave.seqera.io/library/raxml-ng:2.0.4--64ba3515ef69e49c'}"

    input:
    tuple val(meta), path(alignment), path(tree, stageAs: "input_tree.nwk"), val(model)

    output:
    tuple val(meta), path("*.raxml.bestTree") , emit: phylogeny
    tuple val(meta), path("*.raxml.bestModel"), emit: best_model
    tuple val(meta), path("*.raxml.log")      , emit: log
    tuple val("${task.process}"), val('raxmlng'), eval("raxml-ng --version 2>&1 | sed '/RAxML-NG v/!d;s/.*v. //;s/ .*//'"), emit: versions_raxmlng, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // fix random seed for reproducibility if not specified in command line
    if (!(args ==~ /.*--seed.*/)) {args += " --seed=42"}
    """
    raxml-ng \\
        --evaluate \\
        ${args} \\
        --msa ${alignment} \\
        --tree ${tree} \\
        --model ${model} \\
        --threads ${task.cpus} \\
        --prefix ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.raxml.bestTree
    touch ${prefix}.raxml.bestModel
    touch ${prefix}.raxml.log
    """
}
