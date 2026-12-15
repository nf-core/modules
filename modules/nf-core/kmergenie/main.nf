// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KMERGENIE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        kmergenie_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*_report.html"),
        histo: files("*.histo"),
        dat: file("*.dat"),
        pdf: files("*.pdf"),
        log: file("*.kmergenie.log"),
    )

    script:
    def args = kmergenie_args ?: ''
    def prefix = output_prefix ?: id
    def read_list = reads.join("\n")

    """
    echo "${read_list}" > ${prefix}_reads.txt

    kmergenie \\
        ${args} \\
        -o ${prefix} \\
        -t ${task.cpus} \\
        ${prefix}_reads.txt \\
        2>&1 | tee ${prefix}.kmergenie.log
    """

    stub:
    def args = kmergenie_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    touch ${prefix}_report.html
    touch ${prefix}*.histo
    touch ${prefix}.dat
    touch ${prefix}*.pdf
    touch ${prefix}.kmergenie.log
    """
}
