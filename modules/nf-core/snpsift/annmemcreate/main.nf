// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNPSIFT_ANNMEMCREATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_vcf: Path,
        db_vcf_tbi: Path?,
        db_fields: List<String>,
        snpsift_annmemcreate_args: String?
    )

    output:
    record(
        id: id,
        database: file("*.snpsift.vardb", type: 'dir'),
    )

    script:
    def args = snpsift_annmemcreate_args ?: ''
    def fields = db_fields.join(',')

    """
    SnpSift \\
        annmem \\
        -create \\
        ${args} \\
        -dbfile ${db_vcf} \\
        ${fields ? "-fields ${fields}" : ""}
    """

    stub:
    """
    mkdir -p ${db_vcf}.snpsift.vardb
    touch ${db_vcf}.snpsift.vardb/chr1.snpsift.df
    """
}
