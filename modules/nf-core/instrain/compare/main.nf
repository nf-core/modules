// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process INSTRAIN_COMPARE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/af/af10da560967b7bd712dc1851b211cc1fac73bc16f1dd1c75887ec4b03895b51/data'
        : 'community.wave.seqera.io/library/instrain_samtools:0fb3abbc431b98bb'}"

    input:
    tuple val(meta), path(bams), path(profiles)
    path stb_file

    output:
    tuple val(meta), path("*.IS_compare")                                               , emit: compare
    tuple val(meta), path("*.IS_compare/output/*.IS_compare_comparisonsTable.tsv")      , emit: comparisons_table   , optional: true
    tuple val(meta), path("*.IS_compare/output/*.IS_compare_pooled_SNV_data.tsv")       , emit: pooled_snv
    tuple val(meta), path("*.IS_compare/output/*.IS_compare_pooled_SNV_data_keys.tsv")  , emit: snv_keys
    tuple val(meta), path("*.IS_compare/output/*.IS_compare_pooled_SNV_info.tsv")       , emit: snv_info
    tuple val("${task.process}"), val('instrain'), eval("inStrain compare --version 2>&1 | sed -n 's/.*inStrain version //p'"), emit: versions_instrain, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def stb_args = stb_file ? "-s ${stb_file}": ''
    """
    inStrain \\
        compare \\
        -i ${profiles} \\
        -o ${prefix}.IS_compare \\
        --processes ${task.cpus} \\
        --bams ${bams} \\
        ${stb_args} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.IS_compare/output
    touch ${prefix}.IS_compare/output/${prefix}.IS_compare_pooled_SNV_info.tsv
    touch ${prefix}.IS_compare/output/${prefix}.IS_compare_comparisonsTable.tsv
    touch ${prefix}.IS_compare/output/${prefix}.IS_compare_pooled_SNV_data.tsv
    touch ${prefix}.IS_compare/output/${prefix}.IS_compare_pooled_SNV_data_keys.tsv
    """
}
