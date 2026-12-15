// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIKER_MULTI {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        error_vcf: Path?,
        error_vcf_idx: Path?,
        error_intervals: Path?,
        gcbias_exclude_intervals: Path?,
        hybcap_baits: Path?,
        hybcap_targets: Path?,
        rna_gene_model: Path?,
        rna_ribosomal_intervals: Path?,
        wgs_intervals: Path?,
        fasta: Path?,
        fai: Path?,
        riker_multi_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs hybcap_baits, 'baits/*'
    stageAs hybcap_targets, 'targets/*'

    output:
    record(
        id: id,
        alignment_metrics: file("*.alignment-metrics.txt", optional: true),
        base_dist: file("*.base-distribution-by-cycle.txt", optional: true),
        error_indel: file("*.error-indel.txt", optional: true),
        error_mismatch: file("*.error-mismatch.txt", optional: true),
        error_overlap: file("*.error-overlap.txt", optional: true),
        gcbias_detail: file("*.gcbias-detail.txt", optional: true),
        gcbias_summary: file("*.gcbias-summary.txt", optional: true),
        hybcap_metrics: file("*.hybcap-metrics.txt", optional: true),
        hybcap_per_base: file("*.hybcap-per-base.txt*", optional: true),
        hybcap_per_target: file("*.hybcap-per-target.txt", optional: true),
        isize_histogram: file("*.isize-histogram.txt", optional: true),
        isize_metrics: file("*.isize-metrics.txt", optional: true),
        mean_qual: file("*.mean-quality-by-cycle.txt", optional: true),
        pdf: files("*.pdf", optional: true),
        qual_dist: file("*.quality-score-distribution.txt", optional: true),
        rna_biotype: file("*.rna-biotype.txt", optional: true),
        rna_insert_size_histogram: file("*.rna-insert-size-histogram.txt", optional: true),
        rna_insert_size: file("*.rna-insert-size.txt", optional: true),
        rna_metrics: file("*.rna-metrics.txt", optional: true),
        wgs_coverage: file("*.wgs-coverage.txt", optional: true),
        wgs_metrics: file("*.wgs-metrics.txt", optional: true),
        wgs_per_base_bw: file("*.wgs-per-base.bw", optional: true),
    )

    script:
    def args = riker_multi_args ?: ''
    def prefix = output_prefix ?: id
    def reference_arg = fasta ? "--reference ${fasta}" : ''
    if (!hybcap_baits != !hybcap_targets) {
        error("RIKER_MULTI: both 'baits' and 'targets' must be provided together, or neither")
    }
    def error_vcf_arg = error_vcf && error_vcf_idx ? "--error::vcf ${error_vcf}" : ''
    def error_intervals_arg = error_intervals ? "--error::intervals ${error_intervals}" : ''
    def gcbias_exclude_intervals_arg = gcbias_exclude_intervals ? "--gcbias::exclude-intervals ${gcbias_exclude_intervals}" : ''
    def hybcap_opts = (hybcap_baits && hybcap_targets) ? "--hybcap::baits ${hybcap_baits} --hybcap::targets ${hybcap_targets}" : ''
    def rna_gene_model_arg = rna_gene_model ? "--rna::gene-model ${rna_gene_model}" : ''
    def rna_ribosomal_intervals_arg = rna_ribosomal_intervals ? "--rna::ribosomal-intervals ${rna_ribosomal_intervals}" : ''
    def wgs_intervals_arg = wgs_intervals ? "--wgs::intervals ${wgs_intervals}" : ''

    """
    riker multi \\
        -i ${bam} \\
        ${reference_arg} \\
        -o ${prefix} \\
        --threads ${task.cpus} \\
        ${hybcap_opts} \\
        ${error_vcf_arg} \\
        ${error_intervals_arg} \\
        ${gcbias_exclude_intervals_arg} \\
        ${rna_gene_model_arg} \\
        ${rna_ribosomal_intervals_arg} \\
        ${wgs_intervals_arg} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.alignment-metrics.txt
    touch ${prefix}.base-distribution-by-cycle.txt
    touch ${prefix}.mean-quality-by-cycle.txt
    touch ${prefix}.quality-score-distribution.txt
    touch ${prefix}.error-mismatch.txt
    touch ${prefix}.error-overlap.txt
    touch ${prefix}.error-indel.txt
    touch ${prefix}.gcbias-detail.txt
    touch ${prefix}.gcbias-summary.txt
    touch ${prefix}.hybcap-metrics.txt
    touch ${prefix}.hybcap-per-target.txt
    touch ${prefix}.hybcap-per-base.txt
    touch ${prefix}.isize-metrics.txt
    touch ${prefix}.isize-histogram.txt
    touch ${prefix}.wgs-metrics.txt
    touch ${prefix}.wgs-coverage.txt
    touch ${prefix}.base-distribution-by-cycle.pdf
    touch ${prefix}.gcbias-chart.pdf
    touch ${prefix}.isize-histogram.pdf
    touch ${prefix}.mean-quality-by-cycle.pdf
    touch ${prefix}.quality-score-distribution.pdf
    touch ${prefix}.wgs-coverage.pdf
    touch ${prefix}.wgs-per-base.bw
    """
}
