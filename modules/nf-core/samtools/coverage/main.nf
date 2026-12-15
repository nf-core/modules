// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_COVERAGE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        fasta: Path?,
        fai: Path?,
        samtools_coverage_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        coverage: file("*.txt"),
    )

    script:
    def args = samtools_coverage_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""

    if (input.name.endsWith('.cram') && (!fasta || !fai)) {
        error("CRAM input file provided but no reference FASTA and/or FAI index for said reference, both are required for CRAM input.")
    }
    """
    samtools \\
        coverage \\
        ${args} \\
        -o ${prefix}.txt \\
        ${reference} \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq" > ${prefix}.txt
    echo "chr21\t16570000\t16610000\t8741\t39996\t99.9875\t32.4854\t29.6\t59.8" >> ${prefix}.txt
    """
}
