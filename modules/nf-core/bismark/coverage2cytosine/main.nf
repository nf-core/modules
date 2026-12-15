// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_COVERAGE2CYTOSINE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        coverage_file: Path,
        fasta: Path,
        index: Path?,
        bismark_coverage2cytosine_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, 'tmp/*' // This change mounts as directory containing the FASTA file to prevent nested symlinks

    output:
    record(
        id: id,
        coverage: file("*.cov.gz", optional: true),
        report: file("*report.txt.gz"),
        summary: file("*cytosine_context_summary.txt"),
    )

    script:
    def args = bismark_coverage2cytosine_args ?: ''
    def prefix = output_prefix ?: id
    // Without a Bismark index, the folder holding the staged FASTA is the genome
    def genome = index ? "${index}" : 'tmp'
    """
    coverage2cytosine \\
        ${coverage_file} \\
        --genome ${genome} \\
        --output ${prefix} \\
        --gzip \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.cov.gz
    echo "" | gzip > ${prefix}.report.txt.gz
    touch ${prefix}.cytosine_context_summary.txt
    """
}
