// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process RAXMLNG {
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3f/3f55c2bf0706750e87d0fe6c1ed4d0e94a03593972a080d2b9eb275109d15794/data'
        : 'community.wave.seqera.io/library/raxml-ng:2.0.4--64ba3515ef69e49c'}"

    input:
    tuple val(meta), path(alignment), val(model)

    output:
    // either bestTree or bootstraps file is created, depending on options given
    tuple val(meta), path("*.raxml.bestTree")  , emit: phylogeny             , optional:true
    tuple val(meta), path("*.raxml.bootstraps"), emit: phylogeny_bootstrapped, optional:true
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
        ${args} \\
        --msa ${alignment} \\
        --model ${model} \\
        --threads ${task.cpus} \\
        --prefix ${prefix}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def touch_files = args.contains('--bootstrap') || args.contains('--bs-trees') ? "touch ${prefix}.raxml.bootstraps" : "touch ${prefix}.raxml.bestTree"
    """
    ${touch_files}
    """
}
