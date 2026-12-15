// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENMOD_MODELS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_vcf: Path,
        fam: Path?,
        reduced_penetrance: Path?,
        genmod_models_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*_models.vcf"),
    )

    script:
    def args = genmod_models_args ?: ''
    def prefix = output_prefix ?: id
    def family_file = fam ? "--family_file ${fam}" : ""
    def pen_file = reduced_penetrance ? "--reduced_penetrance ${reduced_penetrance}" : ""
    """
    genmod \\
        models \\
        ${args} \\
        ${pen_file} \\
        ${family_file} \\
        --processes ${task.cpus} \\
        --outfile ${prefix}_models.vcf \\
        ${input_vcf}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_models.vcf
    """
}
