// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNPSIFT_SPLIT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: List<Path>,
        snpsift_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        out_vcfs: files("*.vcf"),
    )

    script:
    def args = snpsift_split_args ?: ''
    def prefix = output_prefix ?: id
    if (args.tokenize().contains('-j')) {
        """
        SnpSift \\
            split \\
            ${args} \\
            ${vcf.join(' ')} \\
            > ${prefix}.joined.vcf
        """
    }
    else {
        """
        SnpSift \\
            split \\
            ${args} \\
            ${vcf.join(' ')}
        """
    }

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.chr1.vcf
    touch ${prefix}.chr2.vcf
    """
}
