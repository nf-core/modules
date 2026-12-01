// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process ARRIBA_DOWNLOAD {
    tag "arriba"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f4/f4ea7715f4981b48f0a5b93a1c4db529a9244ed60a08a47bbdf82db780187f2a/data'
        : 'community.wave.seqera.io/library/arriba_wget:a8fc2676e543ae90'}"

    input:
    val(genome)

    output:
    path "blacklist*${genome}*.tsv.gz"    , emit: blacklist
    path "cytobands*${genome}*.tsv"       , emit: cytobands
    path "protein_domains*${genome}*.gff3", emit: protein_domains
    path "known_fusions*${genome}*.tsv.gz", emit: known_fusions
    tuple val("${task.process}"), val('arriba'), eval('arriba -h | grep "Version:" 2>&1 | sed "s/Version:\\s//"'), emit: versions_arriba, topic: versions


    when:
    task.ext.when == null || task.ext.when

    script:
    def arriba_version = '2.5.1'
    """
    wget https://github.com/suhrig/arriba/releases/download/v${arriba_version}/arriba_v${arriba_version}.tar.gz -O arriba_v${arriba_version}.tar.gz --no-check-certificate
    tar -xzvf arriba_v${arriba_version}.tar.gz
    rm arriba_v${arriba_version}.tar.gz
    mv arriba_v${arriba_version}/database/* .
    rm -r arriba_v${arriba_version}


    """

    stub:
    def arriba_version = '2.5.1'
    """
    echo "" | gzip > blacklist_hg38_GRCh38_v${arriba_version}.tsv.gz
    touch protein_domains_hg38_GRCh38_v${arriba_version}.gff3
    touch cytobands_hg38_GRCh38_v${arriba_version}.tsv
    echo "" | gzip > known_fusions_hg38_GRCh38_v${arriba_version}.tsv.gz


    """
}
