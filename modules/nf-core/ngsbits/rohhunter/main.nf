// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NGSBITS_ROHHUNTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        exclude_bed: Path?,
        annotation_beds: List<Path>?,
        ngsbits_rohhunter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = ngsbits_rohhunter_args ?: ''
    def prefix = output_prefix ?: id
    def ann_beds = annotation_beds ? "-annotate ${annotation_beds.join(' ')}" : ''
    def excl_bed = exclude_bed ? "-exclude ${exclude_bed}" : ''

    """
    RohHunter \\
        ${args} \\
        ${ann_beds} \\
        ${excl_bed} \\
        -out ${prefix}.tsv \\
        -in ${vcf}
    """

    stub:
    def args = ngsbits_rohhunter_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.tsv
    """
}
