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
    tuple val(meta), path(reads), path(extra)
    tuple val(meta2), path(adapters)
    tuple val(meta3), path(net)
    val save_insert_sizes
    val save_consensus_adapters
    val save_cardinality

    output:
    tuple val(meta), path("${prefix}_merged.fastq.gz")       , emit: merged
    tuple val(meta), path(unmerged_out)                      , emit: unmerged
    tuple val(meta), path("${prefix}_ihist.txt")             , emit: ihist
    path  "${prefix}.bbmerge.log"                            , emit: log
    tuple val(meta), path("${prefix}.insert_sizes.txt")      , emit: insert_sizes      , optional: true
    tuple val(meta), path("${prefix}.consensus_adapters.fa") , emit: consensus_adapters, optional: true
    tuple val(meta), path("${prefix}.cardinality.txt")       , emit: cardinality       , optional: true
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_list = reads instanceof List ? reads : [reads]
    def interleaved = reads_list.size() == 1
    unmerged_out = interleaved ?
        ["${prefix}_unmerged.fastq.gz"] :
        ["${prefix}_1_unmerged.fastq.gz", "${prefix}_2_unmerged.fastq.gz"]
    def in_reads = interleaved ? "in=\"${reads_list[0].name}\"" : "in1=\"${reads_list[0].name}\" in2=\"${reads_list[1].name}\""
    def out_reads = interleaved ?
        "out=\"${prefix}_merged.fastq.gz\" outu=\"${unmerged_out[0]}\"" :
        "out=\"${prefix}_merged.fastq.gz\" outu1=\"${unmerged_out[0]}\" outu2=\"${unmerged_out[1]}\""
    def extra_reads = extra ? "extra=\"${[extra].flatten().collect { extra_file -> extra_file.name }.join(',')}\"" : ''
    def adapter_files = adapters ? "adapter=\"${[adapters].flatten().collect { adapter_file -> adapter_file.name }.join(',')}\"" : ''
    def net_file = net ? "net=\"${net.name}\"" : ''
    def out_insert = save_insert_sizes ? "outinsert=\"${prefix}.insert_sizes.txt\"" : ''
    def out_adapters = save_consensus_adapters ? "outadapter=\"${prefix}.consensus_adapters.fa\"" : ''
    def out_cardinality = save_cardinality ? "outc=\"${prefix}.cardinality.txt\"" : ''

    """
    bbmerge.sh \\
        -Xmx${task.memory.toGiga()}g \\
        $in_reads \\
        $out_reads \\
        $extra_reads \\
        $adapter_files \\
        $net_file \\
        ihist="${prefix}_ihist.txt" \\
        $out_insert \\
        $out_adapters \\
        $out_cardinality \\
        threads=${task.cpus} \\
        $args \\
        &> "${prefix}.bbmerge.log"
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def reads_list = reads instanceof List ? reads : [reads]
    def interleaved = reads_list.size() == 1
    unmerged_out = interleaved ?
        ["${prefix}_unmerged.fastq.gz"] :
        ["${prefix}_1_unmerged.fastq.gz", "${prefix}_2_unmerged.fastq.gz"]
    def touch_reads = (["${prefix}_merged.fastq.gz"] + unmerged_out).collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    def touch_insert = save_insert_sizes ? "touch \"${prefix}.insert_sizes.txt\"" : ''
    def touch_adapters = save_consensus_adapters ? "touch \"${prefix}.consensus_adapters.fa\"" : ''
    def touch_cardinality = save_cardinality ? "touch \"${prefix}.cardinality.txt\"" : ''

    """
    echo "$args"

    $touch_reads
    touch "${prefix}_ihist.txt"
    touch "${prefix}.bbmerge.log"
    $touch_insert
    $touch_adapters
    $touch_cardinality
    """
}
