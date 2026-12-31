// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process RAXMLNG_ALL {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d0/d092af5536b6d3c787024fe2936c1fc86d3e8da02f74d78bea389381d7a21f3f/data'
        : 'community.wave.seqera.io/library/raxml-ng:2.0.3--118aed1d80be33ec'}"

    input:
    // In subdirectories: a file of an earlier run may have the name of one RAxML-NG writes, which it then refuses or overwrites
    tuple val(meta), path(alignment, stageAs: "input_alignment/*"), path(tree, stageAs: "input_tree/*"), val(model), path(tree_constraint, stageAs: "input_constraint/*"), path(partitions, stageAs: "input_partitions/*"), path(site_weights), val(seed)

    output:
    tuple val(meta), path("${prefix}.raxml.bestTree")              , emit: phylogeny
    tuple val(meta), path("${prefix}.raxml.support*")              , emit: support
    tuple val(meta), path("${prefix}.raxml.bootstraps")            , emit: bootstraps              , optional: true
    tuple val(meta), path("${prefix}.raxml.bestModel")             , emit: best_model
    tuple val(meta), path("${prefix}.raxml.mlTrees")               , emit: ml_trees                , optional: true
    tuple val(meta), path("${prefix}.raxml.startTree")             , emit: start_tree              , optional: true
    tuple val(meta), path("${prefix}.raxml.bestTreeCollapsed")     , emit: best_tree_collapsed     , optional: true
    tuple val(meta), path("${prefix}.raxml.rba")                   , emit: rba                     , optional: true
    tuple val(meta), path("${prefix}.raxml.reduced.phy")           , emit: reduced_alignment       , optional: true
    tuple val(meta), path("${prefix}.raxml.reduced.partition")     , emit: reduced_partitions      , optional: true
    tuple val(meta), path("${prefix}.raxml.bestPartitionTrees")    , emit: best_partition_trees    , optional: true
    tuple val(meta), path("${prefix}.raxml.bootstrapMSA.*.phy")    , emit: bootstrap_msas          , optional: true
    tuple val(meta), path("${prefix}.raxml.bootstrapMSA.partition"), emit: bootstrap_msa_partitions, optional: true
    tuple val(meta), path("${prefix}.raxml.log")                   , emit: log
    tuple val("${task.process}"), val('raxmlng'), eval("raxml-ng --version 2>&1 | sed '/RAxML-NG v/!d;s/.*v. //;s/ .*//'"), emit: versions_raxmlng, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def tree_arg            = tree            ? "--tree ${tree}"                       : ''
    def tree_constraint_arg = tree_constraint ? "--tree-constraint ${tree_constraint}" : ''
    def site_weights_arg    = site_weights    ? "--site-weights ${site_weights}"       : ''
    // 0 is a seed, [] is none
    def seed_arg            = (seed || seed == 0) && !args.contains('--seed') ? "--seed ${seed}" : ''
    // With more than one worker, RAxML-NG crashes at random
    def workers_arg         = args.contains('--workers') ? '' : '--workers 1'
    // A fixed number of threads aborts at times if it exceeds the free physical cores
    """
    raxml-ng \\
        --all \\
        ${args} \\
        --msa ${alignment} \\
        --model ${partitions ?: model} \\
        ${tree_arg} \\
        ${tree_constraint_arg} \\
        ${site_weights_arg} \\
        ${seed_arg} \\
        --threads auto{${task.cpus}} \\
        ${workers_arg} \\
        --prefix ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.raxml.bestTree
    touch ${prefix}.raxml.support
    touch ${prefix}.raxml.bootstraps
    touch ${prefix}.raxml.bestModel
    touch ${prefix}.raxml.mlTrees
    touch ${prefix}.raxml.startTree
    touch ${prefix}.raxml.rba
    touch ${prefix}.raxml.log
    """
}
