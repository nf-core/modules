// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FERROHGVS_NORMALIZE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        variants: Path,
        reference: Path?,
        ferrohgvs_normalize_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        normalized: file("${prefix}.${suffix}"),
    )

    script:
    def args = ferrohgvs_normalize_args ?: ''
    def reference_arg = reference ? "--reference ${reference}" : ""
    prefix = output_prefix ?: id
    suffix = args.contains("--format json") || args.contains("-f json") ? "json" : "txt"
    if ("${variants}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ferro \\
        normalize \\
        --input ${variants} \\
        ${reference_arg} \\
        --output ${prefix}.${suffix} \\
        ${args}
    """

    stub:
    def args = ferrohgvs_normalize_args ?: ''
    prefix = output_prefix ?: id
    suffix = args.contains("--format json") || args.contains("-f json") ? "json" : "txt"
    """
    touch ${prefix}.${suffix}
    """
}
