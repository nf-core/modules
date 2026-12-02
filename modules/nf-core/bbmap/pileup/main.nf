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
    tuple val(meta2), path(fasta), path(orfs)
    val save_basecov
    val save_bincov
    val save_rpkm
    val save_rangecov
    val save_normcov
    val save_normcovo
    val save_outsam

    output:
    tuple val(meta), path("${prefix}.coverage.stats.txt")   , emit: covstats
    tuple val(meta), path("${prefix}.coverage.hist.txt")    , emit: hist
    tuple val(meta), path("${prefix}.pileup.log")           , emit: log
    tuple val(meta), path("${prefix}.coverage.basecov.txt") , emit: basecov  , optional: true
    tuple val(meta), path("${prefix}.coverage.bincov.txt")  , emit: bincov   , optional: true
    tuple val(meta), path("${prefix}.coverage.rpkm.txt")    , emit: rpkm     , optional: true
    tuple val(meta), path("${prefix}.coverage.rangecov.txt"), emit: rangecov , optional: true
    tuple val(meta), path("${prefix}.coverage.normcov.txt") , emit: normcov  , optional: true
    tuple val(meta), path("${prefix}.coverage.normcovo.txt"), emit: normcovo , optional: true
    tuple val(meta), path("${prefix}.coverage.orf.txt")     , emit: orfcov   , optional: true
    tuple val(meta), path("${prefix}.coverage.sam")         , emit: sam      , optional: true
    tuple val("${task.process}"), val('bbmap'), eval("bbversion.sh | grep -v 'Duplicate cpuset'"), emit: versions_bbmap, topic: versions
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), emit: versions_samtools, topic: versions
    tuple val("${task.process}"), val('pigz'), eval('pigz --version 2>&1 | sed "s/^.*pigz[[:space:]]*//"'), emit: versions_pigz, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def ref = fasta ? "ref=\"${fasta.name}\"" : ''
    def orf_in = orfs ? "fastaorf=\"${orfs.name}\" outorf=\"${prefix}.coverage.orf.txt\"" : ''
    def basecov = save_basecov ? "basecov=\"${prefix}.coverage.basecov.txt\"" : ''
    def bincov = save_bincov ? "bincov=\"${prefix}.coverage.bincov.txt\"" : ''
    def rpkm = save_rpkm ? "rpkm=\"${prefix}.coverage.rpkm.txt\"" : ''
    def rangecov = save_rangecov ? "rangecov=\"${prefix}.coverage.rangecov.txt\"" : ''
    def normcov = save_normcov ? "normcov=\"${prefix}.coverage.normcov.txt\"" : ''
    def normcovo = save_normcovo ? "normcovo=\"${prefix}.coverage.normcovo.txt\"" : ''
    def outsam = save_outsam ? "outsam=\"${prefix}.coverage.sam\"" : ''
    """
    pileup.sh \\
        -Xmx${task.memory.toGiga()}g \\
        threads=$task.cpus \\
        in="${bam.name}" \\
        out="${prefix}.coverage.stats.txt" \\
        hist="${prefix}.coverage.hist.txt" \\
        $ref \\
        $orf_in \\
        $basecov \\
        $bincov \\
        $rpkm \\
        $rangecov \\
        $normcov \\
        $normcovo \\
        $outsam \\
        $args \\
        &> "${prefix}.pileup.log"
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def touch_orf = orfs ? "touch \"${prefix}.coverage.orf.txt\"" : ''
    def touch_basecov = save_basecov ? "touch \"${prefix}.coverage.basecov.txt\"" : ''
    def touch_bincov = save_bincov ? "touch \"${prefix}.coverage.bincov.txt\"" : ''
    def touch_rpkm = save_rpkm ? "touch \"${prefix}.coverage.rpkm.txt\"" : ''
    def touch_rangecov = save_rangecov ? "touch \"${prefix}.coverage.rangecov.txt\"" : ''
    def touch_normcov = save_normcov ? "touch \"${prefix}.coverage.normcov.txt\"" : ''
    def touch_normcovo = save_normcovo ? "touch \"${prefix}.coverage.normcovo.txt\"" : ''
    def touch_outsam = save_outsam ? "touch \"${prefix}.coverage.sam\"" : ''
    """
    echo "$args"

    touch "${prefix}.coverage.stats.txt"
    touch "${prefix}.coverage.hist.txt"
    touch "${prefix}.pileup.log"
    $touch_orf
    $touch_basecov
    $touch_bincov
    $touch_rpkm
    $touch_rangecov
    $touch_normcov
    $touch_normcovo
    $touch_outsam
    """
}
