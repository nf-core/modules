// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METAPHLAN_MAKEDB {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        metaphlan_makedb_args: String?
    )

    output:
    record(
        id: id,
        db: file("metaphlan_db_latest"),
    )

    script:
    def args = metaphlan_makedb_args ?: ''

    """
    metaphlan \\
        --install \\
        --nproc ${task.cpus} \\
        --db_dir metaphlan_db_latest \\
        ${args}

    """

    stub:
    def args = metaphlan_makedb_args ?: ''
    def mmi = args.contains('--long_reads') ? 'touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611_xasm20_B3_O3_12.mmi' : ''
    """
    echo "${args}"
    mkdir metaphlan_db_latest
    touch metaphlan_db_latest/mpa_latest
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.1.bt2l
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.2.bt2l
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.3.bt2l
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.4.bt2l
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.rev.1.bt2l
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.rev.2.bt2l
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.fna
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.nwk
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611.pkl
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611_VINFO.csv
    touch metaphlan_db_latest/mpa_vJan26_CHOCOPhlAnSGB_202611_VSG.fna
    ${mmi}

    """
}
