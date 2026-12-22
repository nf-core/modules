// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PRESTO_PAIRSEQ {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3b/3b9062f695043fa77de5e7e5e43c1b55693cae6d9610d9c3e28bef58aef08dad/data'
        : 'community.wave.seqera.io/library/presto:0.7.9--8b5f4848272f2d56'}"

    input:
    tuple val(meta), path(R1_read), path(R2_read)
    val(barcode_position)

    output:
    tuple val(meta), path("*1_pair-pass.fastq.gz"), path("*2_pair-pass.fastq.gz"), emit: reads
    path "*_command_log.txt", emit: logs
    tuple val("${task.process}"), val('presto'), eval('PairSeq.py --version | grep -o "[0-9][0-9.]*" | head -n 1'), emit: versions_presto, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def copyfield = [
        R1         : '--1f BARCODE',
        R2         : '--2f BARCODE',
        R1R2       : '--1f BARCODE --2f BARCODE',
        clustersets: '--1f CLUSTER --2f CLUSTER'
        ].get(barcode_position, '')
    def args = task.ext.args?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    PairSeq.py -1 ${R1_read} \\
               -2 ${R2_read} \\
               --outname ${prefix} \\
               $copyfield \\
               $args \\
               | tee  ${prefix}_command_log.txt

    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}-1_pair-pass.fastq.gz \\
          ${prefix}-2_pair-pass.fastq.gz \\
          ${prefix}_command_log.txt
    """
}
