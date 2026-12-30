// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_SRNASHUFFLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/28/2887e34930d14547d14ea7c39b23838d951a50d9864dacf4024d2c0bde6321ee/data'
        : 'community.wave.seqera.io/library/degrseq_gzip:7364a986ca4d4cf2'}"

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
    // unzip .gz by name (busybox gzip rejects -cdf on plain files), to a file: a failed unzip inside <(...) would not stop the task
    def gzipped  = fasta.name.endsWith('.gz')
    def unzip    = gzipped ? "gzip -cd ${fasta} > unzipped/srnas.fa" : ''
    def input    = gzipped ? 'unzipped/srnas.fa' : fasta
    """
    mkdir -p unzipped
    ${unzip}

    degrseq srna-shuffle \\
        --fasta ${input} \\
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
