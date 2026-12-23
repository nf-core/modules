// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process VGAN_HAPLOCART {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0e/0eebc68c14ecf2905e79efe9acb38e796aca1f6221b77fc4125c7bf83ef6ee4d/data'
        : 'community.wave.seqera.io/library/vgan:4.1.0--65a90dbd8a718a1b'}"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(hcfiles)

    output:
    tuple val(meta), path("${prefix}.txt")          , emit: txt
    tuple val(meta), path("${prefix}.posterior.txt"), emit: posterior, optional: true
    tuple val("${task.process}"), val('vgan'), eval("vgan version 2>&1 | sed 's/^vgan v//'"), emit: versions_vgan, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''
    prefix    = task.ext.prefix ?: "${meta.id}"
    def files = reads instanceof List ? reads : [reads]
    def input = files.size() == 2
        ? "-fq1 ${files[0]} -fq2 ${files[1]}"
        : (files[0].name =~ /\.(fa|fasta|fna)(\.gz)?$/ ? "-f ${files[0]}" : "-fq1 ${files[0]}")
    // -pf is rejected when posteriors are disabled
    def posterior = args.tokenize().contains('-np') ? '' : "-pf ${prefix}.posterior.txt"
    """
    # HaploCart writes index caches next to the resolved graph.giraffe.gbz; a local copy keeps them out of the database
    mkdir hcfiles_task
    ln -s "\${PWD}/${hcfiles}"/* hcfiles_task/
    rm hcfiles_task/graph.giraffe.gbz
    cp ${hcfiles}/graph.giraffe.gbz hcfiles_task/
    mkdir tmp

    vgan haplocart \\
        ${args} \\
        -t ${task.cpus} \\
        --hc-files hcfiles_task \\
        ${input} \\
        -s ${meta.id} \\
        -z tmp \\
        ${posterior} \\
        -o ${prefix}.txt
    """

    stub:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    def posterior = args.tokenize().contains('-np') ? '' : "touch ${prefix}.posterior.txt"
    """
    touch ${prefix}.txt
    ${posterior}
    """
}
