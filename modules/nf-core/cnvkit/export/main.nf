// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CNVKIT_EXPORT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cns: Path,
        cnvkit_export_args: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file(output_file),
    )

    script:
    def prefix = output_prefix ?: id
    def suffix = cnvkit_export_args.tokenize(" ")[0]
    output_file = "${prefix}.${suffix}"
    """
    cnvkit.py export \\
        ${cnvkit_export_args} \\
        ${cns} \\
        -o ${prefix}.${suffix}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = cnvkit_export_args.tokenize(" ")[0]
    output_file = "${prefix}.${suffix}"
    """
    touch ${prefix}.${suffix}
    """
}
