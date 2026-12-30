// Copyright (c) the nf-core community under an open-source MIT license.
process GSTAR {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3a/3a4b4c9cebe987543e001b5dcc9671448409547ee7a32243e729deeee106b2ef/data'
        : 'community.wave.seqera.io/library/gstar_gzip:5aa2a29a9d0b725f'}"

    input:
    tuple val(meta), path(small_rnas)
    tuple val(meta2), path(transcriptome)

    output:
    tuple val(meta), path("${prefix}.gstar.txt"), emit: alignments
    tuple val(meta), path("${prefix}.gstar.log"), emit: log
    tuple val("${task.process}"), val('gstar'), eval("GSTAr.pl -v 2>&1 | sed 's/GSTAr.pl version //' || true"), topic: versions, emit: versions_gstar
    tuple val("${task.process}"), val('rnaplex'), eval("RNAplex --version | sed 's/RNAplex //'"), topic: versions, emit: versions_rnaplex
    tuple val("${task.process}"), val('gzip'), eval("gzip --version 2>&1 | sed '1!d;s/gzip //'"), topic: versions, emit: versions_gzip

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_${meta2.id}"
    // GSTAr writes fixed-name temp files to the working directory; one call per task
    // GSTAr needs whitespace-free transcript names and one sequence line per query
    // unzip .gz by name (busybox gzip rejects -cdf on plain files), to files: a failed unzip in a pipe would not stop the task
    def tx_gz     = transcriptome.name.endsWith('.gz')
    def query_gz  = small_rnas.name.endsWith('.gz')
    def unzip_tx  = tx_gz ? "gzip -cd ${transcriptome} > unzipped/transcripts.fa" : ''
    def unzip_q   = query_gz ? "gzip -cd ${small_rnas} > unzipped/queries.fa" : ''
    def tx_in     = tx_gz ? 'unzipped/transcripts.fa' : transcriptome
    def query_in  = query_gz ? 'unzipped/queries.fa' : small_rnas
    """
    mkdir -p unzipped
    ${unzip_tx}
    ${unzip_q}
    awk '{ sub(/\\r\$/, "") } /^>/ { print \$1; next } { print }' ${tx_in} > gstar_transcripts.fa
    awk '{ sub(/\\r\$/, "") } /^>/ { if (seq != "") print seq; print; seq = ""; next } NF { seq = seq \$0 } END { if (seq != "") print seq }' ${query_in} > gstar_queries.fa

    GSTAr.pl \\
        ${args} \\
        gstar_queries.fa \\
        gstar_transcripts.fa \\
        >| "${prefix}.gstar.txt" \\
        2>| >(tee "${prefix}.gstar.log" >&2)
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_${meta2.id}"
    """
    touch "${prefix}.gstar.txt"
    touch "${prefix}.gstar.log"
    """
}
