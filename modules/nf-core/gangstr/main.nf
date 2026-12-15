// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GANGSTR {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment_files: List<Path>,
        alignment_indices: Set<Path>,
        ref_regions: Path,
        fasta: Path,
        fasta_fai: Path,
        gangstr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        index: file("*.vcf.gz.tbi"),
        samplestats: file("*.samplestats.tab"),
    )

    script:
    def args = gangstr_args ?: ''
    def prefix = output_prefix ?: id

    def input = alignment_files.join(",")

    """
    GangSTR \\
        --bam ${input} \\
        --ref ${fasta} \\
        --regions ${ref_regions} \\
        --out ${prefix} \\
        ${args}

    bgzip -f ${prefix}.vcf
    tabix -f -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.samplestats.tab
    """
}
