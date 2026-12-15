// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTQSCREEN_FASTQSCREEN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        database: Path,
        fastqscreen_fastqscreen_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*.txt"),
        png: file("*.png", optional: true),
        html: file("*.html"),
        fastq: files("*.fastq.gz", optional: true),
    )

    script:
    def args = fastqscreen_fastqscreen_args ?: ""

    """
    fastq_screen --threads ${task.cpus} \\
        --conf ${database}/fastq_screen.conf \\
        ${reads.join(' ')} \\
        ${args} \\
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_screen.html
    touch ${prefix}_screen.png
    touch ${prefix}_screen.txt
    """
}
