// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DREP_COMPARE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastas: Set<Path>,
        drep_compare_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fastas, 'fastas/*'

    output:
    record(
        id: id,
        directory: file(prefix, type: 'dir'),
    )

    script:
    def args = drep_compare_args ?: ''
    prefix = output_prefix ?: id
    """
    dRep \\
        compare \\
        ${prefix} \\
        -p ${task.cpus} \\
        ${args} \\
        -g fastas/*
    """

    stub:
    def args = drep_compare_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "${args}"
    mkdir -p ${prefix}/data ${prefix}/data_tables ${prefix}/dereplicated_genomes ${prefix}/figures ${prefix}/log
    mkdir -p ${prefix}/data/Clustering_files ${prefix}/data/fastANI_files ${prefix}/data/MASH_files

    touch ${prefix}/data/Clustering_files/primary_linkage.pickle
    touch ${prefix}/data/fastANI_files/fastANI_out_{jfkgcosewp,szxnawefbt}{,.matrix}
    touch ${prefix}/data/MASH_files/chunk_0_MASH_table.tsv

    touch ${prefix}/data_tables/{Bdb,Cdb,Mdb,Ndb}.csv

    touch ${prefix}/figures/{Clustering_scatterplots,Primary_clustering_dendrogram}.pdf

    touch ${prefix}/log/cluster_arguments.json
    touch ${prefix}/log/logger.log
    touch ${prefix}/log/warnings.txt
    """
}
