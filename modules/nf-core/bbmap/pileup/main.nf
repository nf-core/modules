// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_PILEUP {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/79/796c337870662b5d46f383372f049637056cb7bcdc35fef43538dd17af624483/data'
        : 'community.wave.seqera.io/library/bbmap_pigz_samtools:73839af161b26da7'}"

    input:
    tuple val(meta), path(bam)
    tuple val(meta2), path(fasta)
    val save_basecov
    val save_bincov

    output:
    tuple val(meta), path("${prefix}.coverage.stats.txt")  , emit: covstats
    tuple val(meta), path("${prefix}.coverage.hist.txt")   , emit: hist
    tuple val(meta), path("${prefix}.coverage.basecov.txt"), emit: basecov, optional: true
    tuple val(meta), path("${prefix}.coverage.bincov.txt") , emit: bincov , optional: true
    tuple val("${task.process}"), val('bbmap'), eval("bbversion.sh | grep -v 'Duplicate cpuset'"), emit: versions_bbmap, topic: versions
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions
    tuple val("${task.process}"), val('pigz'), eval('pigz --version 2>&1 | sed "s/^.*pigz[[:space:]]*//"'), emit: versions_pigz, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def ref = fasta ? "ref=\"${fasta.name}\"" : ''
    def basecov = save_basecov ? "basecov=\"${prefix}.coverage.basecov.txt\"" : ''
    def bincov = save_bincov ? "bincov=\"${prefix}.coverage.bincov.txt\"" : ''
    """
    pileup.sh \\
        -Xmx${task.memory.toGiga()}g \\
        threads=$task.cpus \\
        in="${bam.name}" \\
        out="${prefix}.coverage.stats.txt" \\
        hist="${prefix}.coverage.hist.txt" \\
        $ref \\
        $basecov \\
        $bincov \\
        $args
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def basecov_touch = save_basecov ? "touch \"${prefix}.coverage.basecov.txt\"" : ''
    def bincov_touch = save_bincov ? "touch \"${prefix}.coverage.bincov.txt\"" : ''
    """
    echo "$args"

    touch "${prefix}.coverage.stats.txt"
    touch "${prefix}.coverage.hist.txt"
    $basecov_touch
    $bincov_touch
    """
}
