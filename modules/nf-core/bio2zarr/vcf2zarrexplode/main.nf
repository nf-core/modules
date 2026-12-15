// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIO2ZARR_VCF2ZARREXPLODE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        bio2zarr_vcf2zarrexplode_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        icf: file("*.icf", type: 'dir'),
    )

    script:
    def args = bio2zarr_vcf2zarrexplode_args ?: ''
    def prefix = output_prefix ?: id
    """
    vcf2zarr \\
        explode \\
        ${args} \\
        --worker-processes ${task.cpus} \\
        ${vcf} \\
        ${prefix}.icf
    """

    stub:
    def args = bio2zarr_vcf2zarrexplode_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir ${prefix}.icf
    """
}
