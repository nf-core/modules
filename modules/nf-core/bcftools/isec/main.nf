// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_ISEC {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        tbis: Set<Path>,
        file_list: Path?,
        targets_file: Path?,
        regions_file: Path?,
        bcftools_isec_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix, type: 'dir'),
    )

    script:
    def args = bcftools_isec_args ?: ''
    prefix = output_prefix ?: id
    def targets_file_args = targets_file ? "-T ${targets_file}" : ''
    def regions_file_args = regions_file ? "-R ${regions_file}" : ''
    def vcf_files = file_list ? "-l ${file_list}" : vcfs.join(' ')

    """
    bcftools isec  \\
        ${args} \\
        ${targets_file_args} \\
        ${regions_file_args} \\
        -p ${prefix} \\
        ${vcf_files} \\
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/README.txt
    touch ${prefix}/sites.txt
    echo "" | gzip > ${prefix}/0000.vcf.gz
    touch ${prefix}/0000.vcf.gz.tbi
    echo "" | gzip > ${prefix}/0001.vcf.gz
    touch ${prefix}/0001.vcf.gz.tbi
    """
}
