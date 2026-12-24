// Copyright (c) the nf-core community under an open-source MIT license.
process DEGRSEQ_CLEAVAGESTATS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7b/7bf51567a8bb0e061caacf9dd100453e21d1b3f481266e6be4a53f460784b547/data'
        : 'community.wave.seqera.io/library/degrseq_gzip:223fd832b94e7015'}"

    input:
    tuple val(meta), path(real_w20), path(real_w50), path(shuffled_w20), path(shuffled_w50)
    tuple val(meta2), path(srna_table), path(precursors), path(validated_targets), path(gene_aliases)

    output:
    tuple val(meta), path("${prefix}.miRNA.detected_sites.tsv"), path("${prefix}.tasiRNA.detected_sites.tsv"), emit: detected
    tuple val(meta), path("${prefix}.miRNA.significant_sites.tsv"), path("${prefix}.tasiRNA.significant_sites.tsv"), emit: significant
    tuple val(meta), path("${prefix}.miRNA.window_tests.tsv"), path("${prefix}.tasiRNA.window_tests.tsv"), emit: window_tests
    tuple val(meta), path("${prefix}.miRNA.shuffled_values.tsv.gz"), path("${prefix}.tasiRNA.shuffled_values.tsv.gz"), emit: shuffled_values
    tuple val(meta), path("${prefix}.cleavage-stats.stats.json"), emit: stats
    tuple val("${task.process}"), val('degrseq'), eval('degrseq --version'), emit: versions_degrseq, topic: versions
    tuple val("${task.process}"), val('gzip'), eval("gzip --version 2>&1 | sed '1!d;s/gzip //'"), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    prefix         = task.ext.prefix ?: "${meta.id}"
    def precursor  = precursors ? "--precursors ${precursors}" : ''
    def validated  = validated_targets ? "--validated_targets ${validated_targets}" : ''
    def aliases    = gene_aliases ? "--gene_aliases ${gene_aliases}" : ''
    """
    degrseq cleavage-stats \\
        --real_sites_w20 ${real_w20} \\
        --real_sites_w50 ${real_w50} \\
        --shuffled_sites_w20 ${shuffled_w20} \\
        --shuffled_sites_w50 ${shuffled_w50} \\
        --srna_table ${srna_table} \\
        ${precursor} \\
        ${validated} \\
        ${aliases} \\
        --prefix "${prefix}" \\
        ${args}

    gzip -n "${prefix}.miRNA.shuffled_values.tsv" "${prefix}.tasiRNA.shuffled_values.tsv"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    for cls in miRNA tasiRNA; do
        for table in detected_sites significant_sites window_tests; do
            touch "${prefix}.\${cls}.\${table}.tsv"
        done
        echo "" | gzip -n > "${prefix}.\${cls}.shuffled_values.tsv.gz"
    done
    touch "${prefix}.cleavage-stats.stats.json"
    """
}
