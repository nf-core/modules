// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIO2ZARR_VCF2ZARRCONVERT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        bio2zarr_vcf2zarrconvert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcz: file("*.vcz", type: 'dir'),
    )

    script:
    def args = bio2zarr_vcf2zarrconvert_args ?: ''
    def prefix = output_prefix ?: id
    """
    vcf2zarr \\
        convert \\
        ${args} \\
        --worker-processes ${task.cpus} \\
        ${vcf} \\
        ${prefix}.vcz
    """

    stub:
    def args = bio2zarr_vcf2zarrconvert_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    mkdir ${prefix}.vcz
    """
}
