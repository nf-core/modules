// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARRIBA_DOWNLOAD {
    tag "arriba"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genome: String
    )

    output:
    record(
        id: id,
        blacklist: file("blacklist*${genome}*.tsv.gz"),
        cytobands: file("cytobands*${genome}*.tsv"),
        protein_domains: file("protein_domains*${genome}*.gff3"),
        known_fusions: file("known_fusions*${genome}*.tsv.gz"),
    )

    script:
    def arriba_version = '2.5.0'
    """
    wget https://github.com/suhrig/arriba/releases/download/v${arriba_version}/arriba_v${arriba_version}.tar.gz -O arriba_v${arriba_version}.tar.gz --no-check-certificate
    tar -xzvf arriba_v${arriba_version}.tar.gz
    rm arriba_v${arriba_version}.tar.gz
    mv arriba_v${arriba_version}/database/* .
    rm -r arriba_v${arriba_version}


    """

    stub:
    def arriba_version = '2.5.0'
    """
    echo | gzip > blacklist_hg38_GRCh38_v${arriba_version}.tsv.gz
    touch protein_domains_hg38_GRCh38_v${arriba_version}.gff3
    touch cytobands_hg38_GRCh38_v${arriba_version}.tsv
    echo | gzip > known_fusions_hg38_GRCh38_v${arriba_version}.tsv.gz


    """
}
