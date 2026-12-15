// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENMOD_SCORE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_vcf: Path,
        fam: Path?,
        score_config: Path?,
        genmod_score_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*_score.vcf"),
    )

    script:
    def args = genmod_score_args ?: ''
    def prefix = output_prefix ?: id
    def family_file = fam ? "--family_file ${fam}" : ""
    def config_file = score_config ? "--score_config ${score_config}" : ""
    """
    genmod \\
        score \\
        ${args} \\
        ${family_file} \\
        ${config_file} \\
        --outfile ${prefix}_score.vcf \\
        ${input_vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_score.vcf
    """
}
