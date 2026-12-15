// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ICOUNTMINI_SIGXLS {
    tag id
    label "process_low"

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        segmentation: Path,
        icountmini_sigxls_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sigxls: file("*.sigxls.bed.gz"),
        scores: file("*.scores.tsv"),
    )

    script:
    def args = icountmini_sigxls_args ?: ''
    def prefix = output_prefix ?: id
    """
    iCount-Mini sigxls \\
        ${segmentation} \\
        ${bed} \\
        ${prefix}.sigxls.bed.gz \\
        --scores ${prefix}.scores.tsv \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.sigxls.bed.gz
    touch ${prefix}.scores.tsv
    """
}
