// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PLINK2_HET {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        plink_genotype_file: Path,
        plink_variant_file: Path,
        plink_sample_file: Path,
        plink2_het_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        het: file("*.het"),
    )

    script:
    def args = plink2_het_args ?: ''
    def prefix = output_prefix ?: id
    def mode = plink_genotype_file.extension == "pgen" ? '--pfile' : '--bfile'
    def input = plink_genotype_file.baseName
    """
    plink2 \\
        ${mode} ${input} \\
        ${args} \\
        --threads ${task.cpus} \\
        --het \\
        --out ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.het
    """
}
