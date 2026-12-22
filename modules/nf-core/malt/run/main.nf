// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MALT_RUN {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/04/04619acd696a60852434612e29acb8788e8fa76bd75b18d74d07440d9d6c4474/data'
        : 'community.wave.seqera.io/library/malt:0.62--3674d1b616f9e084'}"

    input:
    tuple val(meta), path(fastqs)
    tuple val(meta2), path(index)

    output:
    tuple val(meta), path("*.rma6")                                , emit: rma6
    tuple val(meta), path("*.{tab,text,sam,tab.gz,text.gz,sam.gz}"), emit: alignments, optional:true
    tuple val(meta), path("*.log")                                 , emit: log
    tuple val("${task.process}"), val("malt"), eval("malt-run --help |& sed '/version/!d;s/.*version //;s/,.*//'"), topic: versions, emit: versions_malt

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    malt-run \\
        -t ${task.cpus} \\
        -v \\
        -o . \\
        ${args} \\
        --inFile ${fastqs.join(' ')} \\
        --index ${index}/ |& tee ${prefix}-malt-run.log
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}-malt-run.log
    touch ${prefix}.rma6
    touch ${prefix}.sam
    """
}
