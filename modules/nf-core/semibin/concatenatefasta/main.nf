// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEMIBIN_CONCATENATEFASTA {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/e6/e6b21b29bcaf9f394b1dd77793d405c1a125a08fadb5269a33c9f716d717bd3f/data'
        : 'community.wave.seqera.io/library/semibin_gzip:3b891521134186f8'}"

    input:
    tuple val(meta), path(fastas)

    output:
    tuple val(meta), path("*.fasta*"), emit: concat_fasta
    tuple val(meta), path("*.log"), emit: log
    tuple val("${task.process}"), val('semibin'), eval("SemiBin2 --version"), topic: versions, emit: versions_semibin

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    SemiBin2 \\
        ${args} \\
        concatenate_fasta \\
        ${args2} \\
        --input-fasta ${fastas} \\
        --output .

    if [ -f concatenated.fa ]; then
       mv concatenated.fa ${prefix}.fasta
    fi

    if [ -f concatenated.fa.gz ]; then
       mv concatenated.fa.gz ${prefix}.fasta.gz
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def stub_command = task.ext.args ==~ /--compression/ ? "echo '' | gzip > ${prefix}.fasta.gz" : "echo '' > ${prefix}.fasta"
    """
    ${stub_command}
    touch SemiBinRun.log
    """
}
