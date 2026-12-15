// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_ESLREFORMAT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seqfile: Path,
        postprocessing_script: String?,
        hmmer_eslreformat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        seqreformated: file("*.*.gz"),
    )

    script:
    def args = hmmer_eslreformat_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args ? args.trim().tokenize(" ")[-1] : "sequences"
    def postprocessing = postprocessing_script ?: ''
    """
    esl-reformat \\
        ${args} \\
        ${seqfile} \\
        ${postprocessing} \\
        | gzip -c > ${prefix}.${suffix}.gz
    """

    stub:
    def args = hmmer_eslreformat_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args ? args.trim().tokenize(" ")[-1] : "sequences"

    """
    echo "" | gzip > ${prefix}.${suffix}.gz
    """
}
