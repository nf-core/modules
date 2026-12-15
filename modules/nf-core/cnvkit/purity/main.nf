// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_PURITY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cns: Path,
        vcf: Path?,
        cnvkit_purity_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        purity: file("*.purity.tsv"),
    )

    script:
    def prefix = output_prefix ?: id
    def vcf_cmd = vcf ? "-v ${vcf}" : ""
    """
    cnvkit.py purity \\
        ${cns} \\
        ${cnvkit_purity_args ?: ''} \\
        ${vcf_cmd} \\
        --output ${prefix}.purity.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.purity.tsv
    """
}
