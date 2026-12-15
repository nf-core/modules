// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ATLAS_CALL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        pmd: Path?,
        recal: Path?,
        fasta: Path,
        fai: Path,
        known_alleles: Path?,
        method: String,
        atlas_call_args: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = atlas_call_args ?: ''
    def recal_file = recal ? "recal=${recal}" : ""
    def pmd_file = pmd ? "pmdFile=${pmd}" : ""
    def known_alleles_file = known_alleles ? "alleles=${known_alleles}" : ""

    def valid_method = ['MLE', 'Bayesian', 'allelePresence', 'randomBase', 'majorityBase']
    if (!valid_method.contains(method)) {
        error("Unrecognised calling method for ATLAS_CALL. Options: MLE, Bayesian, allelePresence, randomBase, majorityBase")
    }

    """
    atlas \\
        task=call \\
        bam=${bam} \\
        fasta=${fasta} \\
        ${recal_file} \\
        ${pmd_file} \\
        ${known_alleles_file} \\
        method=${method} \\
        ${args}
    """

    stub:
    """
    touch ${id}.vcf.gz
    """
}
