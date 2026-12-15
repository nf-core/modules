// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HOMER_ANNOTATEPEAKS {
    tag id
    label 'process_medium'
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        peak: Path,
        fasta: Path,
        gtf: Path,
        homer_annotatepeaks_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        txt: file("*annotatePeaks.txt"),
        stats: file("*annStats.txt", optional: true),
    )

    script:
    def args = homer_annotatepeaks_args ?: ''
    def prefix = output_prefix ?: id
    """
    annotatePeaks.pl \\
        ${peak} \\
        ${fasta} \\
        ${args} \\
        -gtf ${gtf} \\
        -cpu ${task.cpus} \\
        > ${prefix}.annotatePeaks.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.annotatePeaks.txt
    """
}
