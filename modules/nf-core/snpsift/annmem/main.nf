// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNPSIFT_ANNMEM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        vcf_tbi: Path?,
        db_vcf: List<Path>,
        db_vcf_tbi: List<Path>,
        db_vardb: List<Path>?,
        db_fields: List<String>,
        db_prefixes: List<String>,
        snpsift_annmem_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = snpsift_annmem_args ?: ''
    def prefix = output_prefix ?: id
    def dbs = db_vcf
    def all_fields = db_fields
    def prefixes = db_prefixes

    // db_vardb is staged as input so it's present in the work directory;
    // SnpSift finds it automatically next to the VCF as {vcf}.snpsift.vardb/
    def dbfile_args = dbs
        .withIndex()
        .collect { db, i ->
            def f = all_fields[i]
            def fields = f instanceof List ? f.join(',') : f
            def p = prefixes[i]
            "-dbfile ${db}${fields ? " -fields ${fields}" : ''}${p ? " -prefix ${p}" : ''}"
        }

    """
    SnpSift \\
        annmem \\
        ${args} \\
        ${dbfile_args.join(' \\\n        ')} \\
        ${vcf} \\
        | bgzip -c > ${prefix}.vcf.gz

    tabix -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | bgzip -c > ${prefix}.vcf.gz
    echo "" | gzip > ${prefix}.vcf.gz.tbi
    """
}
