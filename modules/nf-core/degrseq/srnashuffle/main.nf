// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_SRNASHUFFLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d306966cf2e617fb3892353b5d48e51c0b20fe3220158524e128df1fc57632c4/data'
        : 'community.wave.seqera.io/library/degrseq:0.1.0--58ec54e1dc9aab9c'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${prefix}.shuffled.fa"), emit: fasta, optional: true
    tuple val(meta), path("${prefix}.[0-9]*.shuffled.fa"), emit: fasta_sets, optional: true
    tuple val(meta), path("${prefix}.srna-shuffle.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    degrseq srna-shuffle \\
        --fasta ${fasta} \\
        --prefix "${prefix}" \\
        ${args}
    """

    stub:
    def args     = task.ext.args ?: ''
    prefix       = task.ext.prefix ?: "${meta.id}"
    def n_given  = args.findAll(/--n_shuffles[= ]+(\d+)/) { _match, number -> number as int }
    def n        = n_given ? n_given.last() : 1000
    def outputs  = args.contains('per_set') ? (0..<n).collect { set -> "${prefix}.${set}.shuffled.fa" } : ["${prefix}.shuffled.fa"]
    """
    # one record per file, as a real run never writes an empty FASTA
    for fasta in ${outputs.collect { name -> "\"${name}\"" }.join(' ')}; do
        printf '>stub_shuffled_0\\nUGACAGAAGAGAGUGAGCAC\\n' > "\$fasta"
    done
    touch "${prefix}.srna-shuffle.stats.json"
    """
}
