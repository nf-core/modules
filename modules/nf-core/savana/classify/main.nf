// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAVANA_CLASSIFY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        savana_classify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        classified_vcf: file("${prefix}.classified.vcf"),
        somatic_vcf: file("${prefix}.classified.somatic.vcf", optional: true),
        germline_vcf: file("${prefix}.classified.germline.vcf", optional: true),
        somatic_bedpe: file("${prefix}.classified.somatic.bedpe", optional: true),
        legacy_vcfs: files("${prefix}.classified.{strict,lenient}.vcf", optional: true),
    )

    script:
    def args = (savana_classify_args ?: '').trim()
    prefix = output_prefix ?: id
    """
    vcf_in="${vcf}"
    if [[ "${vcf}" == *.gz ]]; then
        gunzip -c ${vcf} > ${prefix}.input.vcf
        vcf_in="${prefix}.input.vcf"
    fi

    savana classify \\
        --vcf \${vcf_in} \\
        --output ${prefix}.classified.vcf \\
        --somatic_output ${prefix}.classified.somatic.vcf \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.classified.vcf
    touch ${prefix}.classified.somatic.vcf
    touch ${prefix}.classified.somatic.bedpe
    touch ${prefix}.classified.strict.vcf
    touch ${prefix}.classified.lenient.vcf
    """
}
