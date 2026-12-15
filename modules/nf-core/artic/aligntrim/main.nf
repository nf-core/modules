// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARTIC_ALIGNTRIM {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        samfile: Path,
        scheme_bed: Path,
        normalise_depth: Integer?,
        sort_bam: Boolean?,
        artic_aligntrim_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        primertrimmed_bam: file("*.primertrimmed*.bam"),
        align_trim_report: file("*.align_trim_report.tsv"),
        amp_depth_report: file("*.amp_depth_report.tsv"),
        pre_normalisation_coverage_report: file("*.pre-normalisation.coverage.tsv"),
        post_normalisation_coverage_report: file("*.post-normalisation.coverage.tsv", optional: true),
        qc_summary: file("*.summary.tsv"),
        qc_amplicons: file("*.amplicons.tsv"),
        qc_primer_pairs: file("*.primer_pairs.tsv"),
        qc_split_reads: file("*.split_reads.tsv"),
        qc_overlaps: file("*.overlaps.tsv"),
        rejected_bam: file("*.rejected.bam"),
    )

    script:
    def args = artic_aligntrim_args ?: ''
    def prefix = output_prefix ?: id
    def normalise = normalise_depth ? "--normalise ${normalise_depth}" : ''
    def sort_bam_cmd = sort_bam ? "samtools sort -o ${prefix}.primertrimmed.sorted.bam ${prefix}.primertrimmed.bam && rm ${prefix}.primertrimmed.bam" : ''
    """
    align_trim \\
        --samfile ${samfile} \\
        --output ${prefix}.primertrimmed.bam \\
        --report ${prefix}.align_trim_report.tsv \\
        --amp-depth-report ${prefix}.amp_depth_report.tsv \\
        --qc-prefix ${prefix} \\
        ${normalise} \\
        --rejected-output ${prefix}.rejected.bam \\
        ${args} \\
        ${scheme_bed}

    ${sort_bam_cmd}
    """

    stub:
    def args = artic_aligntrim_args ?: ''
    def prefix = output_prefix ?: id
    def sort_bam_cmd = sort_bam ? "touch ${prefix}.primertrimmed.sorted.bam" : "touch ${prefix}.primertrimmed.bam"
    def post_normalisation_cmd = normalise_depth ? "touch ${prefix}.post-normalisation.coverage.tsv" : ''
    """
    echo ${args}
    ${sort_bam_cmd}
    touch ${prefix}.rejected.bam
    ${post_normalisation_cmd}
    touch ${prefix}.align_trim_report.tsv
    touch ${prefix}.amp_depth_report.tsv
    touch ${prefix}.pre-normalisation.coverage.tsv
    touch ${prefix}.summary.tsv
    touch ${prefix}.amplicons.tsv
    touch ${prefix}.primer_pairs.tsv
    touch ${prefix}.split_reads.tsv
    touch ${prefix}.overlaps.tsv
    """
}
