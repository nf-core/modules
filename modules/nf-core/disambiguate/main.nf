// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DISAMBIGUATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam_a: Path,
        bam_b: Path,
        disambiguate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        disambiguated_bam_a: file("*disambiguatedSpeciesA.bam"),
        disambiguated_bam_b: file("*disambiguatedSpeciesB.bam"),
        ambiguous_bam_a: file("*ambiguousSpeciesA.bam"),
        ambiguous_bam_b: file("*ambiguousSpeciesB.bam"),
        summary: file("*_summary.txt"),
    )

    script:
    def args = disambiguate_args ?: ''
    def prefix = output_prefix ?: id
    """
    ngs_disambiguate \\
        ${bam_a} \\
        ${bam_b} \\
        ${args} \\
        -s ${prefix} \\
        -o .
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.disambiguatedSpeciesA.bam
    touch ${prefix}.disambiguatedSpeciesB.bam
    touch ${prefix}.ambiguousSpeciesA.bam
    touch ${prefix}.ambiguousSpeciesB.bam
    touch ${prefix}_summary.txt
    """
}
