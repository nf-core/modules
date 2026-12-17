// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_BBDUK {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/5671f8753e132d88fd7f82d421c22cb9665f027d904bdb4ad19711d615d947db/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:5e1b6b53d1deccb4'}"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(contaminants)
    tuple val(meta3), path(barcodes)
    tuple val(meta4), path(sideref)
    tuple val(meta5), path(recal_sam)
    tuple val(meta6), path(recal_matrices, stageAs: 'ref')
    val save_matched
    val save_singletons
    val save_stats
    val save_hists
    val save_kmers
    val save_side

    output:
    tuple val(meta), path(reads_out)                      , emit: reads
    tuple val(meta), path("${prefix}.bbduk.log")          , emit: log
    tuple val(meta), path(matched_out)                    , emit: matched_reads  , optional: true
    tuple val(meta), path("${prefix}.singletons.fastq.gz"), emit: singleton_reads, optional: true
    tuple val(meta), path("${prefix}.stats.txt")          , emit: stats          , optional: true
    tuple val(meta), path("${prefix}.refstats.txt")       , emit: refstats       , optional: true
    tuple val(meta), path("${prefix}.rpkm.txt")           , emit: rpkm           , optional: true
    tuple val(meta), path(hists_out)                      , emit: histograms     , optional: true
    tuple val(meta), path("${prefix}.kmers.fasta")        , emit: kmers          , optional: true
    tuple val(meta), path("${prefix}.side.fastq.gz")      , emit: side_reads     , optional: true
    tuple val(meta), path(matrices_out)                   , emit: recal_matrices , optional: true
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    reads_out = meta.single_end ?
        ["${prefix}.trimmed.fastq.gz"] :
        ["${prefix}_1.trimmed.fastq.gz", "${prefix}_2.trimmed.fastq.gz"]
    matched_out = meta.single_end ?
        ["${prefix}.matched.fastq.gz"] :
        ["${prefix}_1.matched.fastq.gz", "${prefix}_2.matched.fastq.gz"]
    def hist_names = ['bhist', 'qhist', 'qchist', 'aqhist', 'bqhist', 'lhist', 'phist', 'gchist', 'enthist', 'khist', 'khistout']
    hists_out = hist_names.collect { name -> "${prefix}.${name}.txt" }
    // BBDuk writes the recalibration matrices to ./ref only when it builds them from a mapped sam file
    if (recal_sam && recal_matrices) {
        error("BBMAP_BBDUK: give recal_sam or recal_matrices, not both; BBDuk would overwrite the staged matrices in ./ref")
    }
    matrices_out = recal_sam ? 'ref' : 'ref.not_written'
    def output_names = (reads_out + matched_out + hists_out + ["${prefix}.bbduk.log", "${prefix}.singletons.fastq.gz", "${prefix}.stats.txt", "${prefix}.refstats.txt", "${prefix}.rpkm.txt", "${prefix}.kmers.fasta", "${prefix}.side.fastq.gz"]).collect { name -> name.toString() }
    if ([reads, contaminants, barcodes, sideref, recal_sam].flatten().any { input -> input && input.name in output_names }) {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    def raw         = meta.single_end ? "in=\"${reads[0].name}\"" : "in1=\"${reads[0].name}\" in2=\"${reads[1].name}\""
    def trimmed     = meta.single_end ? "out=\"${reads_out[0]}\"" : "out1=\"${reads_out[0]}\" out2=\"${reads_out[1]}\""
    def matched     = !save_matched ? '' : meta.single_end ? "outm=\"${matched_out[0]}\"" : "outm=\"${matched_out[0]}\" outm2=\"${matched_out[1]}\""
    def singletons  = save_singletons && !meta.single_end ? "outs=\"${prefix}.singletons.fastq.gz\"" : ''
    def stats       = save_stats ? "stats=\"${prefix}.stats.txt\"" : ''
    // refstats fails with a NullPointerException when no reference is given
    def refstats    = save_stats && contaminants ? "refstats=\"${prefix}.refstats.txt\"" : ''
    def rpkm        = save_stats && contaminants ? "rpkm=\"${prefix}.rpkm.txt\"" : ''
    def hists       = save_hists ? hist_names.collect { name -> "${name}=\"${prefix}.${name}.txt\"" }.join(' ') : ''
    def kmers       = save_kmers ? "dump=\"${prefix}.kmers.fasta\"" : ''
    def side        = save_side ? "sideout=\"${prefix}.side.fastq.gz\"" : ''
    def side_ref    = sideref ? "sideref=\"${[sideref].flatten()[0].name}\"" : ''
    def sam_in      = recal_sam ? "sam=\"${[recal_sam].flatten().join(',')}\"" : ''
    def barcodes_in = barcodes ? "barcodes=\"${[barcodes].flatten().join(',')}\"" : ''
    def contaminants_fa = contaminants ? "ref=\"${[contaminants].flatten().join(',')}\"" : ''
    """
    bbduk.sh \\
        -Xmx${task.memory.toGiga()}g \\
        $raw \\
        $trimmed \\
        $matched \\
        $singletons \\
        $stats \\
        $refstats \\
        $rpkm \\
        $hists \\
        $kmers \\
        $side \\
        $side_ref \\
        $sam_in \\
        $barcodes_in \\
        threads=$task.cpus \\
        $args \\
        $contaminants_fa \\
        &> "${prefix}.bbduk.log"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    reads_out = meta.single_end ?
        ["${prefix}.trimmed.fastq.gz"] :
        ["${prefix}_1.trimmed.fastq.gz", "${prefix}_2.trimmed.fastq.gz"]
    matched_out = meta.single_end ?
        ["${prefix}.matched.fastq.gz"] :
        ["${prefix}_1.matched.fastq.gz", "${prefix}_2.matched.fastq.gz"]
    def hist_names = ['bhist', 'qhist', 'qchist', 'aqhist', 'bqhist', 'lhist', 'phist', 'gchist', 'enthist', 'khist', 'khistout']
    hists_out = hist_names.collect { name -> "${prefix}.${name}.txt" }
    if (recal_sam && recal_matrices) {
        error("BBMAP_BBDUK: give recal_sam or recal_matrices, not both; BBDuk would overwrite the staged matrices in ./ref")
    }
    matrices_out = recal_sam ? 'ref' : 'ref.not_written'
    def output_names = (reads_out + matched_out + hists_out + ["${prefix}.bbduk.log", "${prefix}.singletons.fastq.gz", "${prefix}.stats.txt", "${prefix}.refstats.txt", "${prefix}.rpkm.txt", "${prefix}.kmers.fasta", "${prefix}.side.fastq.gz"]).collect { name -> name.toString() }
    if ([reads, contaminants, barcodes, sideref, recal_sam].flatten().any { input -> input && input.name in output_names }) {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    def matrix_names = ['pmatrix', 'qb012matrix', 'qb123matrix', 'qb234matrix', 'qbpmatrix'].collectMany { matrix -> ["${matrix}_p0", "${matrix}_p1"] }
    def touch_reads      = reads_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    def touch_matched    = save_matched ? matched_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n') : ''
    def touch_singletons = save_singletons && !meta.single_end ? "echo '' | gzip > \"${prefix}.singletons.fastq.gz\"" : ''
    def touch_stats      = save_stats ? "touch \"${prefix}.stats.txt\"" : ''
    def touch_refstats   = save_stats && contaminants ? "touch \"${prefix}.refstats.txt\"" : ''
    def touch_rpkm       = save_stats && contaminants ? "touch \"${prefix}.rpkm.txt\"" : ''
    def touch_hists      = save_hists ? hists_out.collect { hist_file -> "touch \"${hist_file}\"" }.join('\n') : ''
    def touch_kmers      = save_kmers ? "touch \"${prefix}.kmers.fasta\"" : ''
    def touch_side       = save_side ? "echo '' | gzip > \"${prefix}.side.fastq.gz\"" : ''
    def touch_matrices   = recal_sam ? "mkdir -p ref/qual\n" + matrix_names.collect { matrix -> "echo '' | gzip > \"ref/qual/${matrix}.txt.gz\"" }.join('\n') : ''
    """
    touch "${prefix}.bbduk.log"
    $touch_reads
    $touch_matched
    $touch_singletons
    $touch_stats
    $touch_refstats
    $touch_rpkm
    $touch_hists
    $touch_kmers
    $touch_side
    $touch_matrices
    """
}
