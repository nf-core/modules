// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process RAXMLNG_MOOSE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d0/d092af5536b6d3c787024fe2936c1fc86d3e8da02f74d78bea389381d7a21f3f/data'
        : 'community.wave.seqera.io/library/raxml-ng:2.0.3--118aed1d80be33ec'}"

    input:
    // In a subdirectory: RAxML-NG overwrites an alignment with the name of the reduced alignment it writes
    tuple val(meta), path(alignment, stageAs: "input_alignment/*"), val(data_type)

    output:
    tuple val(meta), path("${prefix}.raxml.moose.bestModel"), emit: best_model
    tuple val(meta), path("${prefix}.raxml.moose.json")     , emit: json
    tuple val(meta), path("${prefix}.raxml.startTree")      , emit: start_tree       , optional: true
    tuple val(meta), path("${prefix}.raxml.rba")            , emit: rba              , optional: true
    tuple val(meta), path("${prefix}.raxml.reduced.phy")    , emit: reduced_alignment, optional: true
    tuple val(meta), path("${prefix}.raxml.log")            , emit: log
    tuple val("${task.process}"), val('raxmlng'), eval("raxml-ng --version 2>&1 | sed '/RAxML-NG v/!d;s/.*v. //;s/ .*//'"), emit: versions_raxmlng, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // fix random seed for reproducibility if not specified in command line
    if (!(args ==~ /.*--seed.*/)) {args += " --seed=42"}
    """
    raxml-ng \\
        --moose \\
        ${args} \\
        --msa ${alignment} \\
        --data-type ${data_type} \\
        --threads ${task.cpus} \\
        --prefix ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "GTR+FO+G4, noname = 1-1" > ${prefix}.raxml.moose.bestModel
    echo '{}' > ${prefix}.raxml.moose.json
    touch ${prefix}.raxml.startTree
    touch ${prefix}.raxml.rba
    touch ${prefix}.raxml.log
    """
}
