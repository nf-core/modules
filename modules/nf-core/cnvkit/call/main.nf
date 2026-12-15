// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_CALL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cns: Path,
        vcf: Path?,
        cnvkit_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cns: file("*.cns"),
    )

    script:
    def prefix = output_prefix ?: id
    def vcf_cmd = vcf ? "-v ${vcf}" : ""
    """
    cnvkit.py call \\
        ${cns} \\
        ${vcf_cmd} \\
        ${cnvkit_call_args ?: ''} \\
        -o ${prefix}.cns
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.cns
    """
}
