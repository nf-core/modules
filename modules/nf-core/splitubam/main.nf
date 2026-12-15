// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPLITUBAM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        splitubam_args: String?
    )

    output:
    record(
        id: id,
        bam: files("*.bam"),
    )

    script:
    def args = splitubam_args ?: ''
    """
    splitubam \\
        ${args} \\
        --threads ${task.cpus} \\
        ${bam}
    """

    stub:
    def args = splitubam_args ?: ''
    def match = args ==~ /(?s).*--split\s+(\d+).*/
    def create_cmd = ""
    if (match) {
        def n_splits = args.replaceFirst(/(?s).*?--split\s+(\d+).*/, '$1').toInteger()
        create_cmd = (1..n_splits)
            .collect { i ->
                def formattedIteration = i < 10 ? "00${i}" : i < 100 ? "0${i}" : "${i}"
                "touch ${formattedIteration}.${bam}.bam"
            }
            .join(" ")
    }
    else {
        error("No `--split N` detected in args")
    }
    """
    ${create_cmd}
    """
}
