// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RUSTQC {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        bai: Path,
        gtf: Path,
        rustqc_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        dupradar: files("${prefix}/dupradar/*"),
        featurecounts: files("${prefix}/featurecounts/*"),
        preseq: file("${prefix}/preseq/*"),
        samtools: files("${prefix}/samtools/*"),
        rseqc: files("${prefix}/rseqc/**"),
        qualimap: files("${prefix}/qualimap/**"),
    )

    script:
    prefix = output_prefix ?: id
    def args = rustqc_args ?: ''
    def paired = single_end ? '' : '--paired'
    """
    rustqc rna \\
        ${bam} \\
        --gtf ${gtf} \\
        ${paired} \\
        --threads ${task.cpus} \\
        --outdir ${prefix} \\
        --sample-name ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/{dupradar,featurecounts,preseq,samtools} \\
            ${prefix}/rseqc/{bam_stat,infer_experiment,read_duplication,read_distribution,junction_annotation,junction_saturation,inner_distance,tin} \\
            ${prefix}/qualimap/{raw_data_qualimapReport,images_qualimapReport}

    touch ${prefix}/dupradar/${prefix}_{duprateExpDens,duprateExpBoxplot,expressionHist}.png \\
          ${prefix}/dupradar/${prefix}_{dupMatrix,intercept_slope,dup_intercept_mqc,duprateExpDensCurve_mqc}.txt

    touch ${prefix}/featurecounts/${prefix}.featureCounts.tsv \\
          ${prefix}/featurecounts/${prefix}.featureCounts.tsv.summary \\
          ${prefix}/featurecounts/${prefix}.featureCounts.biotype.tsv.summary \\
          ${prefix}/featurecounts/${prefix}.{biotype_counts,biotype_counts_mqc,biotype_counts_rrna_mqc}.tsv

    touch ${prefix}/rseqc/bam_stat/${prefix}.bam_stat.txt \\
          ${prefix}/rseqc/infer_experiment/${prefix}.infer_experiment.txt \\
          ${prefix}/rseqc/read_duplication/${prefix}.{pos.DupRate,seq.DupRate}.xls \\
          ${prefix}/rseqc/read_duplication/${prefix}.DupRate_plot.{r,png} \\
          ${prefix}/rseqc/read_distribution/${prefix}.read_distribution.txt \\
          ${prefix}/rseqc/junction_annotation/${prefix}.{junction.xls,junction.bed,junction_plot.r,junction_annotation.log,splice_events.png,splice_junction.png} \\
          ${prefix}/rseqc/junction_saturation/${prefix}.junctionSaturation_{plot.r,plot.png,summary.txt} \\
          ${prefix}/rseqc/inner_distance/${prefix}.inner_distance{.txt,_freq.txt,_plot.r,_plot.png,_summary.txt,_mean.txt} \\
          ${prefix}/rseqc/tin/${prefix}.{tin.xls,summary.txt}

    touch ${prefix}/preseq/${prefix}.lc_extrap.txt \\
          ${prefix}/samtools/${prefix}.{flagstat,idxstats,stats} \\
          ${prefix}/qualimap/rnaseq_qc_results.txt \\
          ${prefix}/qualimap/qualimapReport.html
    touch "${prefix}/qualimap/raw_data_qualimapReport/coverage_profile_along_genes_(total).txt"
    """
}
