// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PHAROKKA_INSTALLDATABASES {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        pharokka_installdatabases_args: String?
    )

    output:
    record(
        pharokka_db: file("${prefix}/", type: 'dir')
    )

    script:
    def args = pharokka_installdatabases_args ?: ''
    prefix = 'pharokka_db'
    """
    install_databases.py \\
        --outdir ${prefix} \\
        ${args}
    """

    stub:
    prefix = 'pharokka_db'
    """
    mkdir -p ${prefix}
    touch ${prefix}/1Aug2023_data.tsv
    touch ${prefix}/1Aug2023_genomes.fa.msh
    touch ${prefix}/CARD{,.dbtype,.index,.lookup,.source}
    touch ${prefix}/CARD_h{,.dbtype,.index}
    echo "" | gzip > ${prefix}/VFDB_setB_pro.fas.gz
    touch ${prefix}/VFDBclusterRes_cluster.tsv
    touch ${prefix}/VFDBclusterRes_rep_seq.fasta
    touch ${prefix}/all_phrogs.h3m
    touch ${prefix}/aro_index.tsv
    touch ${prefix}/phrog_annot_v4.tsv
    touch ${prefix}/phrogs_db{,.dbtype,.index}
    touch ${prefix}/phrogs_profile_db{,.dbtype,.index}
    touch ${prefix}/phrogs_profile_db_consensus{,.dbtype,.index}
    touch ${prefix}/phrogs_profile_db_h{,.index}
    touch ${prefix}/phrogs_profile_db_seq{,.dbtype,.index}
    touch ${prefix}/phrogs_profile_db_seq_h{,.index}
    touch ${prefix}/vfdb{,.dbtype,.index,.lookup,.source}
    touch ${prefix}/vfdb_h{,.dbtype,.index}
    """
}
