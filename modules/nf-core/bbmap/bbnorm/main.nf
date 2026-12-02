// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_BBNORM {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d9/d9b3afe386472e257b93b0cdef0ac76e9a792ee0787963738e31b49b25efbfa2/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:44cdaf601123e54a'}"

    input:
    tuple val(meta), path(fastq), path(extra)
    val save_tossed
    val save_hist
    val save_histout
    val save_peaks
    val save_depth_bins

    output:
    tuple val(meta), path(reads_out)                 , emit: fastq
    tuple val(meta), path("${prefix}.bbnorm.log")    , emit: log
    tuple val(meta), path(tossed_out)                , emit: tossed_reads, optional: true
    tuple val(meta), path("${prefix}.hist.txt")      , emit: hist        , optional: true
    tuple val(meta), path("${prefix}.histout.txt")   , emit: histout     , optional: true
    tuple val(meta), path("${prefix}.peaks.txt")     , emit: peaks       , optional: true
    tuple val(meta), path("${prefix}.lowdepth.fastq.gz") , emit: fastq_lowdepth , optional: true
    tuple val(meta), path("${prefix}.middepth.fastq.gz") , emit: fastq_middepth , optional: true
    tuple val(meta), path("${prefix}.highdepth.fastq.gz"), emit: fastq_highdepth, optional: true
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    reads_out = meta.single_end ?
        ["${prefix}.nm.fastq.gz"] :
        ["${prefix}_1.nm.fastq.gz", "${prefix}_2.nm.fastq.gz"]
    tossed_out = meta.single_end ?
        ["${prefix}.tossed.fastq.gz"] :
        ["${prefix}_1.tossed.fastq.gz", "${prefix}_2.tossed.fastq.gz"]

    input  = meta.single_end ? "in=\"${[fastq].flatten().collect { reads_file -> reads_file.name }.join(',')}\"" : "in=\"${fastq[0].name}\" in2=\"${fastq[1].name}\""
    output = meta.single_end ? "out=\"${reads_out[0]}\"" : "out1=\"${reads_out[0]}\" out2=\"${reads_out[1]}\""
    def tossed  = !save_tossed ? '' : meta.single_end ? "outt=\"${tossed_out[0]}\"" : "outt=\"${tossed_out[0]}\" outt2=\"${tossed_out[1]}\""
    def hist    = save_hist ? "hist=\"${prefix}.hist.txt\"" : ''
    def histout = save_histout ? "histout=\"${prefix}.histout.txt\"" : ''
    def peaks   = save_peaks ? "peaks=\"${prefix}.peaks.txt\"" : ''
    def depth_bins = save_depth_bins ? "outlow=\"${prefix}.lowdepth.fastq.gz\" outmid=\"${prefix}.middepth.fastq.gz\" outhigh=\"${prefix}.highdepth.fastq.gz\"" : ''
    def extra_reads = extra ? "extra=\"${[extra].flatten().collect { extra_file -> extra_file.name }.join(',')}\"" : ''

    memory = '-Xmx3g'
    if ( ! task.memory ) {
        log.info '[BBNorm]: Available memory not known, defaulting to 3 GB. Specify process memory requirements to change this.'
    } else {
        memory = "-Xmx${Math.round(Math.max(1, Math.floor(task.memory.toGiga() * 0.95)))}g"
    }

    // Nextflow forwards the host's \$TMPDIR into Singularity/Apptainer containers without
    // bind-mounting it, so multipass temp files must stay under the task's own (bound) work dir.
    """
    mkdir -p tmp

    bbnorm.sh \\
        $input \\
        $output \\
        $extra_reads \\
        $tossed \\
        $hist \\
        $histout \\
        $peaks \\
        $depth_bins \\
        tmpdir=tmp \\
        $args \\
        threads=$task.cpus \\
        $memory \\
        &> "${prefix}.bbnorm.log"

    rm -rf tmp
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    reads_out = meta.single_end ?
        ["${prefix}.nm.fastq.gz"] :
        ["${prefix}_1.nm.fastq.gz", "${prefix}_2.nm.fastq.gz"]
    tossed_out = meta.single_end ?
        ["${prefix}.tossed.fastq.gz"] :
        ["${prefix}_1.tossed.fastq.gz", "${prefix}_2.tossed.fastq.gz"]
    def touch_reads   = reads_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    def touch_tossed  = save_tossed ? tossed_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n') : ''
    def touch_hist    = save_hist ? "touch \"${prefix}.hist.txt\"" : ''
    def touch_histout = save_histout ? "touch \"${prefix}.histout.txt\"" : ''
    def touch_peaks   = save_peaks ? "touch \"${prefix}.peaks.txt\"" : ''
    def touch_depth_bins = save_depth_bins ? ["lowdepth", "middepth", "highdepth"].collect { bin -> "echo '' | gzip > \"${prefix}.${bin}.fastq.gz\"" }.join('\n') : ''
    """
    echo "$args"

    touch "${prefix}.bbnorm.log"
    $touch_reads
    $touch_tossed
    $touch_hist
    $touch_histout
    $touch_peaks
    $touch_depth_bins
    """
}
