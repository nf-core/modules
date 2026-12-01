// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_REPAIR {
    tag "$meta.id"
    label 'process_single'
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d9/d9b3afe386472e257b93b0cdef0ac76e9a792ee0787963738e31b49b25efbfa2/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:44cdaf601123e54a'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${prefix}*_repaired.fastq.gz"), emit: repaired
    tuple val(meta), path("${prefix}_singleton.fastq.gz"), emit: singleton
    path  "${prefix}.repair.sh.log"                      , emit: log
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def num_reads = reads instanceof List ? reads.size() : 1
    if (num_reads > 2) {
        error "bbmap/repair expects one interleaved FASTQ or two paired FASTQ files, got ${num_reads}"
    }
    def in_reads  = num_reads == 1 ? "in=\"${reads[0].name}\"" : "in=\"${reads[0].name}\" in2=\"${reads[1].name}\""
    def out_reads = num_reads == 1 ? "out=\"${prefix}_repaired.fastq.gz\" outs=\"${prefix}_singleton.fastq.gz\""
                                   : "out=\"${prefix}_1_repaired.fastq.gz\" out2=\"${prefix}_2_repaired.fastq.gz\" outs=\"${prefix}_singleton.fastq.gz\""
    """
    repair.sh \\
        -Xmx${task.memory.toGiga()}g \\
        $in_reads \\
        $out_reads \\
        threads=${task.cpus} \\
        ${args} \\
        &> "${prefix}.repair.sh.log"
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def num_reads = reads instanceof List ? reads.size() : 1
    if (num_reads > 2) {
        error "bbmap/repair expects one interleaved FASTQ or two paired FASTQ files, got ${num_reads}"
    }
    def out_reads = num_reads == 1 ? "echo '' | gzip > \"${prefix}_repaired.fastq.gz\""
                                   : "echo '' | gzip > \"${prefix}_1_repaired.fastq.gz\" ; echo '' | gzip > \"${prefix}_2_repaired.fastq.gz\""
    """
    echo "$args"
    $out_reads
    echo '' | gzip > "${prefix}_singleton.fastq.gz"
    touch "${prefix}.repair.sh.log"
    """
}
