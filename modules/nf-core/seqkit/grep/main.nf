// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SEQKIT_GREP {
    tag "${meta.id}"
    label 'process_low'


    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c8/c854c28b0f0a7a895f283f230367875922689c9b20fa1bca5474bc9999e56ff2/data'
        : 'community.wave.seqera.io/library/seqkit:2.14.0--fe9cf2addeefb114'}"

    input:
    tuple val(meta), path(sequence)
    path pattern
    val out_ext

    output:
    tuple val(meta), path("*.{fa,fq,fa.gz,fq.gz}"), emit: filter
    tuple val("${task.process}"), val('seqkit'), eval('seqkit version | sed "s/seqkit v//"'), emit: versions_seqkit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def compression_suffix = sequence.getExtension() == "gz" ? ".gz" : ""
    // fasta or fastq. Exact pattern match .fasta or .fa suffix with optional .gz (gzip) suffix
    def output_type = out_ext ?: ("${sequence}" ==~ /(.*f[astn]*a(.gz)?$)/ ? "fa" : "fq")
    def suffix = output_type + compression_suffix
    def pattern_file = pattern ? "-f ${pattern}" : ""
    """
    seqkit \\
        grep \\
        ${args} \\
        --threads ${task.cpus} \\
        ${pattern_file} \\
        ${sequence} \\
        -o ${prefix}.${suffix} \\
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def compression_suffix = sequence.getExtension() == "gz" ? ".gz" : ""
    // fasta or fastq. Exact pattern match .fasta or .fa suffix with optional .gz (gzip) suffix
    def output_type = out_ext ?: ("${sequence}" ==~ /(.*f[astn]*a(.gz)?$)/ ? "fa" : "fq")
    def suffix = output_type + compression_suffix
    """
    echo ${args}

    if [ "${compression_suffix}" = ".gz" ]; then
        echo "" | gzip > ${prefix}.${suffix}
    else
        touch ${prefix}.${suffix}
    fi
    """
}
