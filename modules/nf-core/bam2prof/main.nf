// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process BAM2PROF {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/69/697d6aea5536c6786c9a491592daa53c0974f9386fb0f4b1aeeb4598ab08ba75/data'
        : 'community.wave.seqera.io/library/bam2prof:1.1.3--43c2dd98d051c3cd'}"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("${prefix}_5p.prof"), emit: prof_5p
    tuple val(meta), path("${prefix}_3p.prof"), emit: prof_3p
    tuple val("${task.process}"), val('bam2prof'), eval("bam2prof --version | sed 's/^bam2prof //'"), emit: versions_bam2prof, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args   ?: ''
    prefix        = task.ext.prefix ?: "${meta.id}"
    // Without -paired, bam2prof skips reads flagged as paired
    def paired    = meta.single_end ? '' : '-paired'
    // With -fa, the substitution profiles are restricted to non-CpG sites (or CpG sites with -cpg)
    def reference = fasta ? "-fa ${fasta}" : ''
    """
    bam2prof \\
        ${args} \\
        ${paired} \\
        ${reference} \\
        -5p ${prefix}_5p.prof \\
        -3p ${prefix}_3p.prof \\
        ${bam}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_5p.prof
    touch ${prefix}_3p.prof
    """
}
