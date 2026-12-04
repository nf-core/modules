// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process VIENNARNA_RNAFOLD {
    tag '$rna_fastq'
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/a5/a5c03c5a3d7e3ff00f96c6c8e3745d40e6fd3825113eb9123252acb8bf9736a4/data'
        : 'community.wave.seqera.io/library/viennarna:2.8.0--b3b0a829d08de22e'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("*.fold")                                                             , emit: rnafold_txt
    tuple val(meta), path("*.ps")                                                               , emit: rnafold_ps
    tuple val("${task.process}"), val('RNAfold'), eval("RNAfold --version 2>&1 | sed -n '1s/RNAfold //p'"), emit: versions_rnafold, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: meta.id ?: "${fasta.getName()}"
    """
    RNAfold \\
        ${args} \\
        --jobs=${task.cpus} \\
        --infile=${fasta} \\
        --outfile=${prefix}.fold
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id ?: "${fasta.getName()}"
    """
    touch ${prefix}.fold
    touch ${prefix}.ps
    """
}
