// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MUSE_CALL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tumor_bam: Path,
        tumor_bai: Path,
        normal_bam: Path,
        normal_bai: Path,
        reference: Path,
        muse_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.MuSE.txt"),
    )

    script:
    def args = muse_call_args ?: ''
    def prefix = output_prefix ?: id
    """
    MuSE \\
        call \\
        ${args} \\
        -f ${reference} \\
        -O ${prefix}  \\
        -n ${task.cpus} \\
        ${tumor_bam}    \\
        ${normal_bam}
    """

    stub:
    def args = muse_call_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    touch ${prefix}.MuSE.txt
    """
}
