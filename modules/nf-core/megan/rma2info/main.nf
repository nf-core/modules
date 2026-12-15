// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MEGAN_RMA2INFO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        rma6: Path,
        megan_summary: Boolean,
        megan_rma2info_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt.gz"),
        megan_summary: file("*.megan", optional: true),
    )

    script:
    def args = megan_rma2info_args ?: ''
    def prefix = output_prefix ?: id
    def summary = megan_summary ? "-es ${prefix}.megan" : ""
    """
    rma2info \\
        -i ${rma6} \\
        -o ${prefix}.txt.gz \\
        ${summary} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.txt.gz
    touch ${prefix}.megan
    """
}
