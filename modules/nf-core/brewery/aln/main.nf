// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BREWERY_ALN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/bb/bb4777fc4ecd80002a5917ffc26e7d5b5a403bc071709034a15513490ead2886/data'
        : 'community.wave.seqera.io/library/brewery:1.0.2--e3c7ab9a1f492337'}"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(index)
    tuple val(meta3), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}.bam"), emit: bam
    tuple val(meta), path("${prefix}.log"), emit: log
    tuple val("${task.process}"), val('brewery'), eval("brewery version | sed -n 's/^brewery //p'"), topic: versions, emit: versions_brewery

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def cram_ref = fasta ? "--cram-ref ${fasta}" : ''
    def read_files = reads instanceof List ? reads : [reads]
    if (read_files.any { read_file -> "${read_file}" == "${prefix}.bam" }) {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    // One file: single-end or merged reads, or the read pairs of a BAM; two files: paired-end FASTQ
    """
    INDEX=\$(find -L ./ -name "*.rybwt" | sed 's/\\.rybwt\$//')

    brewery \\
        aln \\
        ${args} \\
        -t ${task.cpus} \\
        ${cram_ref} \\
        -f "${prefix}.bam" \\
        "\${INDEX}" \\
        ${reads} \\
        2> >(tee "${prefix}.log" >&2)
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo ${args}

    touch "${prefix}.bam"
    touch "${prefix}.log"
    """
}
