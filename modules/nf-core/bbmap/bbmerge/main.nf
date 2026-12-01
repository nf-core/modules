// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_BBMERGE {
    tag "$meta.id"
    label 'process_single'
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d9/d9b3afe386472e257b93b0cdef0ac76e9a792ee0787963738e31b49b25efbfa2/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:44cdaf601123e54a'}"

    input:
    tuple val(meta), path(reads)
    val(interleave)

    output:
    tuple val(meta), path("*_merged.fastq.gz")  , emit: merged
    tuple val(meta), path("*_unmerged.fastq.gz"), emit: unmerged
    tuple val(meta), path("*_ihist.txt")        , emit: ihist
    path  "*.log"                               , emit: log
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def in_reads = ( interleave ) ? "in=${reads[0]}" : "in1=${reads[0]} in2=${reads[1]}"
    def out_reads = ( interleave ) ? "out=${prefix}_merged.fastq.gz outu=${prefix}_unmerged.fastq.gz" : "out=${prefix}_merged.fastq.gz outu1=${prefix}_1_unmerged.fastq.gz outu2=${prefix}_2_unmerged.fastq.gz"

    """
    maxmem=\$(echo \"$task.memory\"| sed 's/ GB/g/g')
    bbmerge.sh \\
        -Xmx\$maxmem \\
        $in_reads \\
        $out_reads \\
        ihist=${prefix}_ihist.txt \\
        $args \\
        &> ${prefix}.bbmerge.log
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def out_files = ( interleave ) ? "${prefix}_merged.fastq.gz ${prefix}_unmerged.fastq.gz" :
        "${prefix}_merged.fastq.gz ${prefix}_1_unmerged.fastq.gz ${prefix}_2_unmerged.fastq.gz"

    """
    echo "" | gzip | tee $out_files
    touch ${prefix}_ihist.txt
    touch ${prefix}.bbmerge.log
    """
}
