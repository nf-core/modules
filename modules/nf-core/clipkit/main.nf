// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLIPKIT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        aln: Path,
        auxiliary_file: Path?,
        out_format: String?,
        clipkit_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clipkit: file("${prefix}.${out_extension}"),
        log: file("${prefix}.${out_extension}.log"),
        metadata: file("${prefix}.${out_extension}.txt"),
        complementary: file("${prefix}.${out_extension}.complement", optional: true),
        json: file("${prefix}.${out_extension}.report.json", optional: true),
    )

    script:
    def args = clipkit_args ?: ''
    prefix = output_prefix ?: id
    out_extension = out_format ? out_format : "clipkit"
    def aux_flag = auxiliary_file ? "--auxiliary_file ${auxiliary_file}" : ''
    """
    clipkit \\
        ${args} \\
        ${aux_flag} \\
        --threads ${task.cpus} \\
        ${aln} \\
        --output ${prefix}.${out_extension} \\
        --log \\
        2>&1 | tee ${prefix}.${out_extension}.txt
    """

    stub:
    def args = clipkit_args ?: ''
    prefix = output_prefix ?: id
    out_extension = out_format ? out_format : "clipkit"
    """
    echo ${args}

    touch ${prefix}.${out_extension}
    touch ${prefix}.${out_extension}.log
    touch ${prefix}.${out_extension}.txt
    ${args.contains('--complement') ? "touch ${prefix}.${out_extension}.complement" : ''}
    ${args.contains('--report_json') ? "touch ${prefix}.${out_extension}.report.json" : ''}
    """
}
