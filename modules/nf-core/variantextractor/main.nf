// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VARIANTEXTRACTOR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        variantextractor_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/variantextractor.py", checkIfExists: true), 'variantextractor.py'

    output:
    record(
        id: id,
        vcf: file("*.vcf"),
    )

    script:
    def prefix = output_prefix ?: id
    def pass_only = variantextractor_args?.contains('--pass-only') ? 'True' : 'False'
    def ensure_pairs = variantextractor_args?.contains('--no-ensure-pairs') ? 'False' : 'True'
    """
    ./variantextractor.py '${vcf.name}' '${pass_only}' '${ensure_pairs}' '${prefix}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.extracted.vcf
    """
}
