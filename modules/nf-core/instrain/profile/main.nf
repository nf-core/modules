// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process INSTRAIN_PROFILE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/af/af10da560967b7bd712dc1851b211cc1fac73bc16f1dd1c75887ec4b03895b51/data'
        : 'community.wave.seqera.io/library/instrain_samtools:0fb3abbc431b98bb'}"

    input:
    tuple val(meta), path(bam)
    path genome_fasta
    path genes_fasta
    path stb_file

    output:
    tuple val(meta), path("*.IS")                               , emit: profile
    tuple val(meta), path("*.IS/output/*.IS_SNVs.tsv")          , emit: snvs
    tuple val(meta), path("*.IS/output/*.IS_gene_info.tsv")     , emit: gene_info       , optional: true
    tuple val(meta), path("*.IS/output/*.IS_genome_info.tsv")   , emit: genome_info
    tuple val(meta), path("*.IS/output/*.IS_linkage.tsv")       , emit: linkage
    tuple val(meta), path("*.IS/output/*.IS_mapping_info.tsv")  , emit: mapping_info
    tuple val(meta), path("*.IS/output/*.IS_scaffold_info.tsv") , emit: scaffold_info
    tuple val("${task.process}"), val('instrain'), eval("inStrain profile --version 2>&1 | sed -n 's/.*inStrain version //p'"), emit: versions_instrain, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genes_args = genes_fasta ? "-g ${genes_fasta}": ''
    def stb_args = stb_file ? "-s ${stb_file}": ''
    """
    inStrain \\
        profile \\
        ${bam} \\
        ${genome_fasta} \\
        -o ${prefix}.IS \\
        -p ${task.cpus} \\
        ${genes_args} \\
        ${stb_args} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.IS/output
    touch ${prefix}.IS/output/${prefix}.IS_SNVs.tsv
    touch ${prefix}.IS/output/${prefix}.IS_gene_info.tsv
    touch ${prefix}.IS/output/${prefix}.IS_genome_info.tsv
    touch ${prefix}.IS/output/${prefix}.IS_linkage.tsv
    touch ${prefix}.IS/output/${prefix}.IS_mapping_info.tsv
    touch ${prefix}.IS/output/${prefix}.IS_scaffold_info.tsv
    """
}
