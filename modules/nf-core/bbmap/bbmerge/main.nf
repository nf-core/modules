// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_BBMERGE {
    tag "$meta.id"
    label 'process_low'
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d9/d9b3afe386472e257b93b0cdef0ac76e9a792ee0787963738e31b49b25efbfa2/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:44cdaf601123e54a'}"

    input:
    tuple val(meta), path(reads)
    val save_insert_sizes
    val save_adapters

    output:
    tuple val(meta), path("${prefix}_merged.fastq.gz")   , emit: merged
    tuple val(meta), path("${prefix}*_unmerged.fastq.gz"), emit: unmerged
    tuple val(meta), path("${prefix}_ihist.txt")         , emit: ihist
    path  "${prefix}.bbmerge.log"                        , emit: log
    tuple val(meta), path("${prefix}_insert_sizes.txt")  , emit: insert_sizes, optional: true
    tuple val(meta), path("${prefix}_adapters.fa")       , emit: adapters, optional: true
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_list = reads instanceof List ? reads : [reads]
    def interleaved = reads_list.size() == 1
    def in_reads = interleaved ? "in=\"${reads_list[0].name}\"" : "in1=\"${reads_list[0].name}\" in2=\"${reads_list[1].name}\""
    def out_reads = interleaved ?
        "out=\"${prefix}_merged.fastq.gz\" outu=\"${prefix}_unmerged.fastq.gz\"" :
        "out=\"${prefix}_merged.fastq.gz\" outu1=\"${prefix}_1_unmerged.fastq.gz\" outu2=\"${prefix}_2_unmerged.fastq.gz\""
    def out_insert = save_insert_sizes ? "outinsert=\"${prefix}_insert_sizes.txt\"" : ''
    def out_adapters = save_adapters ? "outadapter=\"${prefix}_adapters.fa\"" : ''

    """
    bbmerge.sh \\
        -Xmx${task.memory.toGiga()}g \\
        $in_reads \\
        $out_reads \\
        ihist="${prefix}_ihist.txt" \\
        $out_insert \\
        $out_adapters \\
        threads=${task.cpus} \\
        $args \\
        &> "${prefix}.bbmerge.log"
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_list = reads instanceof List ? reads : [reads]
    def interleaved = reads_list.size() == 1
    def unmerged_files = interleaved ? "\"${prefix}_unmerged.fastq.gz\"" : "\"${prefix}_1_unmerged.fastq.gz\" \"${prefix}_2_unmerged.fastq.gz\""
    def touch_insert = save_insert_sizes ? "touch \"${prefix}_insert_sizes.txt\"" : ''
    def touch_adapters = save_adapters ? "touch \"${prefix}_adapters.fa\"" : ''

    """
    echo "$args"
    for fastq in "${prefix}_merged.fastq.gz" $unmerged_files; do
        echo "" | gzip > "\$fastq"
    done
    touch "${prefix}_ihist.txt"
    touch "${prefix}.bbmerge.log"
    $touch_insert
    $touch_adapters
    """
}
