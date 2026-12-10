// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_REPAIR {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/5671f8753e132d88fd7f82d421c22cb9665f027d904bdb4ad19711d615d947db/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:5e1b6b53d1deccb4'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path(repaired_out)                  , emit: repaired
    tuple val(meta), path("${prefix}_singleton.fastq.gz"), emit: singleton
    tuple val(meta), path("${prefix}.repair.sh.log")     , emit: log
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_list = [reads].flatten()
    def num_reads = reads_list.size()
    if (num_reads > 2) {
        error "bbmap/repair expects one interleaved FASTQ or two paired FASTQ files, got ${num_reads}"
    }
    repaired_out = num_reads == 1 ?
        ["${prefix}_repaired.fastq.gz"] :
        ["${prefix}_1_repaired.fastq.gz", "${prefix}_2_repaired.fastq.gz"]
    def output_names = (repaired_out + ["${prefix}_singleton.fastq.gz"]).collect { name -> name.toString() }
    if (reads_list.any { read -> read.name in output_names }) {
        error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    }
    def in_reads  = num_reads == 1 ? "in=\"${reads_list[0].name}\"" : "in=\"${reads_list[0].name}\" in2=\"${reads_list[1].name}\""
    def out_reads = num_reads == 1 ? "out=\"${repaired_out[0]}\"" : "out=\"${repaired_out[0]}\" out2=\"${repaired_out[1]}\""
    """
    repair.sh \\
        -Xmx${task.memory.toGiga()}g \\
        $in_reads \\
        $out_reads \\
        outs="${prefix}_singleton.fastq.gz" \\
        threads=${task.cpus} \\
        ${args} \\
        &> "${prefix}.repair.sh.log"
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_list = [reads].flatten()
    def num_reads = reads_list.size()
    if (num_reads > 2) {
        error "bbmap/repair expects one interleaved FASTQ or two paired FASTQ files, got ${num_reads}"
    }
    repaired_out = num_reads == 1 ?
        ["${prefix}_repaired.fastq.gz"] :
        ["${prefix}_1_repaired.fastq.gz", "${prefix}_2_repaired.fastq.gz"]
    def output_names = (repaired_out + ["${prefix}_singleton.fastq.gz"]).collect { name -> name.toString() }
    if (reads_list.any { read -> read.name in output_names }) {
        error "Input and output names are the same, use \"task.ext.prefix\" to disambiguate!"
    }
    def touch_repaired = repaired_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    """
    echo "$args"

    touch "${prefix}.repair.sh.log"
    $touch_repaired
    echo '' | gzip > "${prefix}_singleton.fastq.gz"
    """
}
