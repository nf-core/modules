// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MEGAN_DAA2INFO {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        daa: Path,
        megan_summary: Boolean,
        megan_daa2info_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt_gz: file("*.txt.gz"),
        megan: file("*.megan", optional: true),
    )

    script:
    def args = megan_daa2info_args ?: ''
    def prefix = output_prefix ?: id
    def summary = megan_summary ? "-es ${prefix}.megan" : ""

    """
    daa2info \\
        -i ${daa} \\
        -o ${prefix}.txt.gz \\
        ${summary} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def megan_cmd = megan_summary ? "touch ${prefix}.megan" : ""

    """
    echo "" | gzip > ${prefix}.txt.gz
    ${megan_cmd}
    """
}
