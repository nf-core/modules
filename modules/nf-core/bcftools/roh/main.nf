// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_ROH {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        af_file: Path?,
        af_file_tbi: Path?,
        genetic_map: Path?,
        regions_file: Path?,
        samples_file: Path?,
        targets_file: Path?,
        bcftools_roh_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        roh: file("*.roh"),
    )

    script:
    def args = bcftools_roh_args ?: ''
    def prefix = output_prefix ?: id
    def af_read = af_file ? "--AF-file ${af_file}" : ''
    def gen_map = genetic_map ? "--genetic-map ${genetic_map}" : ''
    def reg_file = regions_file ? "--regions-file ${regions_file}" : ''
    def samp_file = samples_file ? "--samples-file ${samples_file}" : ''
    def targ_file = targets_file ? "--targets-file ${targets_file}" : ''
    """
    bcftools \\
        roh \\
        ${args} \\
        ${af_read} \\
        ${gen_map} \\
        ${reg_file} \\
        ${samp_file} \\
        ${targ_file} \\
        -o ${prefix}.roh \\
        ${vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.roh
    """
}
