// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BBMAP_CLUMPIFY {
    tag "$meta.id"
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/5671f8753e132d88fd7f82d421c22cb9665f027d904bdb4ad19711d615d947db/data'
        : 'community.wave.seqera.io/library/bbmap_pigz:5e1b6b53d1deccb4'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path(reads_out)               , emit: reads
    tuple val(meta), path("${prefix}.clumpify.log"), emit: log
    tuple val("${task.process}"), val('bbmap'), eval('bbversion.sh | grep -v "Duplicate cpuset"'), emit: versions_bbmap, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    reads_out = meta.single_end ?
        ["${prefix}.clumped.fastq.gz"] :
        ["${prefix}_1.clumped.fastq.gz", "${prefix}_2.clumped.fastq.gz"]
    def raw      = meta.single_end ? "in=\"${reads[0].name}\"" : "in1=\"${reads[0].name}\" in2=\"${reads[1].name}\""
    def clumped  = meta.single_end ? "out=\"${reads_out[0]}\"" : "out1=\"${reads_out[0]}\" out2=\"${reads_out[1]}\""
    // with usetmpdir=t the temp files would otherwise go to $TMPDIR, outside the task directory
    """
    clumpify.sh \\
        -Xmx${task.memory.toGiga()}g \\
        $raw \\
        $clumped \\
        threads=${task.cpus} \\
        tmpdir=. \\
        $args \\
        >| "${prefix}.clumpify.log" 2>&1
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    reads_out = meta.single_end ?
        ["${prefix}.clumped.fastq.gz"] :
        ["${prefix}_1.clumped.fastq.gz", "${prefix}_2.clumped.fastq.gz"]
    def output_command = reads_out.collect { out_file -> "echo '' | gzip > \"${out_file}\"" }.join('\n')
    """
    echo "$args"

    touch "${prefix}.clumpify.log"
    $output_command
    """
}
