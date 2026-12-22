// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MACSE_REFINEALIGNMENT {
    tag "${meta}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/6e/6ef5b202192cdde17567afb391153739c006c0603bec9d53c75f254d21e22a20/data'
        : 'community.wave.seqera.io/library/macse:2.07--ce9a33b04dc63cf5'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*_NT.{fa,fas,fasta,aln}"), emit: nt
    tuple val(meta), path("*_AA.{fa,fas,fasta,aln}"), emit: aa
    tuple val("${task.process}"), val("macse"), eval("macse --version | sed -n 's/.*V\\([0-9]*\\.[0-9]*\\).*/\\1/p'"), topic: versions, emit: versions_macse

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // MACSE names its outputs after the input: <name>_NT.<ext> and <name>_AA.<ext>
    """
    macse -prog refineAlignment \\
        -align ${fasta} \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    """
    echo ${args}
    touch ${fasta.baseName}_NT.${fasta.extension}
    touch ${fasta.baseName}_AA.${fasta.extension}
    """
}
