// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SHASTA {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d9/d9eb1dba3a6f4b3df95ec14989c0dcc45049489284c95abb3bdaf4fdb0ee8e8d/data'
        : 'community.wave.seqera.io/library/shasta:0.14.0--71ce6f1eeffd786f'}"

    input:
    tuple val(meta), path(reads)
    val model

    output:
    tuple val(meta), path("*_Assembly.fasta.gz"), emit: assembly
    tuple val(meta), path("*_Assembly.gfa.gz")  , emit: gfa
    tuple val(meta), path("ShastaRun/")                 , emit: results
    tuple val("${task.process}"), val('shasta'), eval("shasta --version | sed -n '1s/.* //p'"), emit: versions_shasta, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def config = model ?: 'Nanopore-Oct2021'
    """
    # shasta requires uncompressed
    zcat -f $reads > reads.fq

    # run shasta
    shasta \\
        --input reads.fq \\
        --config $config \\
        $args \\
        --threads $task.cpus

    # compress results
    gzip -c ShastaRun/Assembly.fasta > ${prefix}_Assembly.fasta.gz
    gzip -c ShastaRun/Assembly.gfa   > ${prefix}_Assembly.gfa.gz

    # cleanup temp files
    rm reads.fq
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}_Assembly.fasta.gz
    echo "" | gzip > ${prefix}_Assembly.gfa.gz
    mkdir -p ShastaRun
    """
}
