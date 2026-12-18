// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FUSIONCATCHER_FUSIONCATCHER {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/71/711b2072dfa52b6efec249ee558b5ba1f9c50a917085d2773bf1b2cd55307e77/data'
        : 'community.wave.seqera.io/library/fusioncatcher:1.33--243ae22973f4f72e'}"

    input:
    tuple val(meta), path(fastqs)
    tuple val(meta2), path(reference)

    output:
    tuple val(meta), path("*.fusion-genes.txt"), emit: fusions, optional: true
    tuple val(meta), path("*.summary.txt")     , emit: summary, optional: true
    tuple val(meta), path("*.log")             , emit: log
    tuple val("${task.process}"), val('fusioncatcher'), eval("fusioncatcher --version |& sed 's/.* //'"), topic: versions, emit: versions_fusioncatcher

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def input = fastqs.join(",")

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[FusionCatcher] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }
    """
    fusioncatcher \\
        --input=${input} \\
        --output=. \\
        --data=${reference} \\
        --threads=${task.cpus} \\
        --Xmx=${avail_mem}M \\
        ${args}

    mv final-list_candidate-fusion-genes.txt ${prefix}.fusion-genes.txt
    mv summary_candidate_fusions.txt ${prefix}.summary.txt
    mv fusioncatcher.log ${prefix}.log
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.fusion-genes.txt
    touch ${prefix}.summary.txt
    touch ${prefix}.log
    """
}
