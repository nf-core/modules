// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIO2ZARR_VCFPARTITION {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        index: Path,
        bio2zarr_vcfpartition_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        partitions: file("*.tsv"),
    )

    script:
    def args = bio2zarr_vcfpartition_args ?: ''
    def prefix = output_prefix ?: id
    """
    vcfpartition \\
        ${args} \\
        ${vcf} \\
        > ${prefix}.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
