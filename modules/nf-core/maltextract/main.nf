// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MALTEXTRACT {

    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/90/908fb0fd95516f91026df526e5603b82f5b663be977a70a10131aa6b01dcde5b/data'
        : 'community.wave.seqera.io/library/hops:0.35--ec5d92deb3e899f2'}"

    input:
    tuple val(meta), path(rma6)
    path taxon_list
    path ncbi_dir

    output:
    tuple val(meta), path("results")      , emit: results
    tuple val("${task.process}"), val('maltextract'), eval('MaltExtract --help | head -n 2 | tail -n 1 | sed \'s/MaltExtract version//\''), emit: versions_maltextract, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    MaltExtract \\
        -Xmx${task.memory.toGiga()}g \\
        -p $task.cpus \\
        -i ${rma6.join(' ')} \\
        -t $taxon_list \\
        -r $ncbi_dir \\
        -o results/ \\
        $args
    """

    stub:
    """
    mkdir -p results
    """
}
