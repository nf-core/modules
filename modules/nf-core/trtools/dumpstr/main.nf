// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRTOOLS_DUMPSTR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        filter_regions: List<Path>?,
        filter_regions_tbi: List<Path>?,
        trtools_dumpstr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
        samplog: file("*.samplog.tab"),
        loclog: file("*.loclog.tab"),
    )

    script:
    def args = trtools_dumpstr_args ?: ''
    def prefix = output_prefix ?: "${id}_dumpstr"
    if ("${vcf}" == "${prefix}.vcf" || "${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    def region_names = filter_regions ? filter_regions.collect { region -> region.name.replaceFirst(/\.bed\.gz$/, '') }.join(',') : ''
    def filter_regions_arg = filter_regions ? "--filter-regions ${filter_regions.join(',')}" : ''
    def filter_regions_names_arg = filter_regions ? "--filter-regions-names ${region_names}" : ''

    """
    dumpSTR \\
        --vcf ${vcf} \\
        --out ${prefix} \\
        --zip \\
        ${filter_regions_arg} \\
        ${filter_regions_names_arg} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: "${id}_dumpstr"

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.samplog.tab
    touch ${prefix}.loclog.tab
    """
}
