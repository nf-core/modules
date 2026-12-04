// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process PICRUST2_PIPELINE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/13f82b8ec57396806e8af2f49ad03d7c21fe36245fa52e426f2c853fd0f7d70c/data'
        : 'community.wave.seqera.io/library/picrust2:2.6.4--1df06404ed910714'}"

    input:
    tuple val(meta), path(sequences), path(otu_table)

    output:
    tuple val(meta), path("${prefix}/")                              , emit: output_dir
    tuple val(meta), path("${prefix}/*_reduced.tre")                 , emit: trees
    tuple val(meta), path("${prefix}_metagenome_*_abundances.tsv.gz"), emit: function_abundances
    tuple val(meta), path("${prefix}_pathway_abundances.tsv.gz")     , emit: pathway_abundances
    tuple val("${task.process}"), val('picrust2'), eval("picrust2_pipeline.py --version | sed 's/PICRUSt2 //'"), topic: versions, emit: versions_picrust2

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    picrust2_pipeline.py \\
        --study_fasta ${sequences} \\
        --input ${otu_table} \\
        --processes ${task.cpus} \\
        --output ${prefix} \\
        ${args}

    cp ${prefix}/pathways_out/path_abun_unstrat.tsv.gz ${prefix}_pathway_abundances.tsv.gz

    for metagenome_dir in ${prefix}/*_metagenome_out; do
        func_type=\$(basename \$metagenome_dir _metagenome_out)
        cp \${metagenome_dir}/pred_metagenome_unstrat.tsv.gz ${prefix}_metagenome_\${func_type}_abundances.tsv.gz
    done
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    touch ${prefix}/bac_reduced.tre
    echo "" | gzip > ${prefix}_metagenome_EC_abundances.tsv.gz
    echo "" | gzip > ${prefix}_pathway_abundances.tsv.gz
    """
}
