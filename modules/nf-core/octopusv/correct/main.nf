// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_CORRECT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        octopusv_correct_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        svcf: file("*.svcf"),
    )

    script:
    def args = octopusv_correct_args ?: ''
    def prefix = output_prefix ?: id

    """
    vcf_in="${vcf}"
    if [[ "${vcf}" == *.gz ]]; then
        gunzip -c ${vcf} > ${prefix}.input.vcf
        vcf_in="${prefix}.input.vcf"
    fi

    octopusv correct \\
        -i \${vcf_in} \\
        -o ${prefix}.svcf \\
        ${args}
    """

    stub:
    def args = octopusv_correct_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}.svcf
    """
}
