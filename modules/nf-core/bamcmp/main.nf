// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMCMP {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        primary_aligned_bam: Path,
        contaminant_aligned_bam: Path,
        bamcmp_args: String?,
        output_prefix: String?,
        output_prefix2: String?
    )

    output:
    record(
        id: id,
        primary_filtered_bam: file("${prefix}.bam"),
        contamination_bam: file("${prefix2}.bam"),
    )

    script:
    def args = bamcmp_args ?: ''
    prefix = output_prefix ?: "${id}_primary"
    prefix2 = output_prefix2 ?: "${id}_contaminant"

    if ("${primary_aligned_bam}" == "${prefix}.bam" || "${contaminant_aligned_bam}" == "${prefix}.bam") {
        error("Input and output names for the primary-genome bam file are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${primary_aligned_bam}" == "${prefix2}.bam" || "${contaminant_aligned_bam}" == "${prefix2}.bam") {
        error("Input and output names for the contaminant-genome bam file are the same, use \"output_prefix2\" to disambiguate!")
    }
    if ("primary_aligned_bam" == "contaminant_aligned_bam") {
        error("Input file names for the two bam files are the same, ensure they are renamed upstream.")
    }
    if ("${prefix}.bam" == "${prefix2}.bam") {
        error("Output names for the two bam files are identical, use \"output_prefix\" and \"output_prefix2\" to disambiguate!")
    }
    """
    bamcmp \\
        -1 ${primary_aligned_bam} \\
        -2 ${contaminant_aligned_bam} \\
        -A ${prefix}.sam \\
        -B ${prefix2}.sam \\
        ${args}

    # Convert SAM outputs to BAM to ensure proper BAM format
    samtools view -b -o ${prefix}.bam ${prefix}.sam
    samtools view -b -o ${prefix2}.bam ${prefix2}.sam
    rm ${prefix}.sam ${prefix2}.sam
    """

    stub:
    prefix = output_prefix ?: "${id}_primary"
    prefix2 = output_prefix2 ?: "${id}_contaminant"

    if ("${primary_aligned_bam}" == "${prefix}.bam" || "${contaminant_aligned_bam}" == "${prefix}.bam") {
        error("Input and output names for the primary-genome bam file are the same, use \"output_prefix\" to disambiguate!")
    }
    if ("${primary_aligned_bam}" == "${prefix2}.bam" || "${contaminant_aligned_bam}" == "${prefix2}.bam") {
        error("Input and output names for the contaminant-genome bam file are the same, use \"output_prefix2\" to disambiguate!")
    }
    if ("primary_aligned_bam" == "contaminant_aligned_bam") {
        error("Input file names for the two bam files are the same, ensure they are renamed upstream.")
    }
    if ("${prefix}.bam" == "${prefix2}.bam") {
        error("Output names for the two bam files are identical, use \"output_prefix\" and \"output_prefix2\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix2}.bam
    """
}
