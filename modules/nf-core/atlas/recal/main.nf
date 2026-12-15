// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ATLAS_RECAL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        empiric: Path?,
        readgroups: Path?,
        alleles: Path?,
        invariant_sites: Path?,
        atlas_recal_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        recal_patterns: file("*.txt"),
    )

    script:
    def args = atlas_recal_args ?: ''
    def prefix = output_prefix ?: id

    def PMD = empiric ? "pmdFile=${empiric}" : ""
    def ALLELES = alleles ? "alleleFile=${alleles}" : ""
    def INVARIANTS = invariant_sites ? "window=${invariant_sites}" : ""
    def READGROUPS = readgroups ? "poolReadGroups=${readgroups}" : ""

    """
    atlas \\
        task=recal \\
        bam=${bam} \\
        ${PMD} \\
        ${READGROUPS} \\
        ${ALLELES} \\
        ${INVARIANTS} \\
        out=${prefix} \\
        ${args}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_recalibrationEM.txt
    """
}
