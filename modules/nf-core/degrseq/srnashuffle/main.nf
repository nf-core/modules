// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_SRNASHUFFLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7b/7bf51567a8bb0e061caacf9dd100453e21d1b3f481266e6be4a53f460784b547/data'
        : 'community.wave.seqera.io/library/degrseq_gzip:223fd832b94e7015'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${prefix}.shuffled.fa.gz"), emit: fasta, optional: true
    tuple val(meta), path("${prefix}.[0-9]*.shuffled.fa.gz"), emit: fasta_sets, optional: true
    tuple val(meta), path("${prefix}.srna-shuffle.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions
    tuple val("${task.process}"), val('gzip'), eval("gzip --version 2>&1 | sed '1!d;s/gzip //'"), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    // unzip to a file: a failed unzip inside <(...) would not stop the task
    """
    mkdir -p unzipped
    gzip -cdf "${fasta}" > unzipped/srnas.fa

    degrseq srna-shuffle \\
        --fasta unzipped/srnas.fa \\
        --prefix "${prefix}" \\
        ${args}

    gzip -n "${prefix}".*shuffled.fa
    """

    stub:
    def args     = task.ext.args ?: ''
    prefix       = task.ext.prefix ?: "${meta.id}"
    def n_given  = args.findAll(/--n_shuffles[= ]+(\d+)/) { _match, number -> number as int }
    def n        = n_given ? n_given.last() : 1000
    def outputs  = args.contains('per_set') ? (0..<n).collect { set -> "${prefix}.${set}.shuffled.fa.gz" } : ["${prefix}.shuffled.fa.gz"]
    """
    # one record per file, as a real run never writes an empty FASTA
    for fasta in ${outputs.collect { name -> "\"${name}\"" }.join(' ')}; do
        printf '>stub_shuffled_0\\nUGACAGAAGAGAGUGAGCAC\\n' | gzip -n > "\$fasta"
    done
    touch "${prefix}.srna-shuffle.stats.json"
    """
}
