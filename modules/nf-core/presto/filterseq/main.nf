// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PRESTO_FILTERSEQ {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3b/3b9062f695043fa77de5e7e5e43c1b55693cae6d9610d9c3e28bef58aef08dad/data'
        : 'community.wave.seqera.io/library/presto:0.7.9--8b5f4848272f2d56'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*_quality-pass.fastq.gz"),  emit: reads
    path "*_command_log.txt" , emit: logs
    tuple val("${task.process}"), val('presto'), eval('FilterSeq.py --version | grep -o "[0-9][0-9.]*" | head -n 1'), emit: versions_presto, topic: versions
    path "*.tab" , emit: log_tab

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def log_prefix = reads.simpleName
    """
    FilterSeq.py quality \\
    -s $reads \\
    --outname ${prefix} \\
    --log ${log_prefix}.log \\
    --nproc ${task.cpus} \\
    $args > ${prefix}_command_log.txt

    ParseLog.py -l ${log_prefix}.log $args2 -f ID QUALITY
   """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def log_prefix = reads.baseName.replaceFirst(/\.f(ast)?q$/, '')
    """
    touch ${prefix}_quality-pass.fastq.gz \\
        ${prefix}_command_log.txt \\
        ${log_prefix}.log \\
        ${log_prefix}_table.tab
    """
}
