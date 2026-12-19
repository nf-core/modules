// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process RUSTQC {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f7/f759fe5ccb70eefd5651a2bfb3378b837b1ae44da72d4f11c488636849c96ad7/data'
        : 'community.wave.seqera.io/library/rustqc:1.0.0--97c4c76cf1aac75b'}"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(gtf)
    tuple val(meta3), path(bed)

    output:
    tuple val(meta), path("${prefix}/dupradar/*"),                                                      emit: dupradar, optional: true
    tuple val(meta), path("${prefix}/featurecounts/*"),                                                 emit: featurecounts, optional: true
    tuple val(meta), path("${prefix}/preseq/*"),                                                        emit: preseq, optional: true
    tuple val(meta), path("${prefix}/samtools/*"),                                                      emit: samtools, optional: true
    tuple val(meta), path("${prefix}/rseqc/**"),                                                        emit: rseqc, optional: true
    tuple val(meta), path("${prefix}/rseqc/split_bam/*.split_bam.txt"),                                 emit: split_bam, optional: true
    tuple val(meta), path("${prefix}/qualimap/**"),                                                     emit: qualimap, optional: true
    tuple val(meta), path("${prefix}/bigwig/*.bigWig"),                                                 emit: bigwig, optional: true
    tuple val("${task.process}"), val('rustqc'), eval("rustqc --version 2>&1 | sed -n '1s/rustqc //; 1s/ .*//p'"),  emit: versions_rustqc, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    def paired = meta.single_end ? '' : '--paired'
    def gtf_arg = gtf ? "--gtf ${gtf}" : ''
    def bed_arg = bed ? "--split-bam-bed ${bed}" : ''
    """
    rustqc rna \\
        ${bam} \\
        ${gtf_arg} \\
        ${bed_arg} \\
        ${paired} \\
        --threads ${task.cpus} \\
        --outdir ${prefix} \\
        --sample-name ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}/{dupradar,featurecounts,preseq,samtools} \\
            ${prefix}/rseqc/{bam_stat,infer_experiment,read_duplication,read_distribution,junction_annotation,junction_saturation,inner_distance,tin,gene_body_coverage,read_gc} \\
            ${prefix}/qualimap/{raw_data_qualimapReport,images_qualimapReport} \\
            ${prefix}/bigwig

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
          ${prefix}/rseqc/tin/${prefix}.{tin.xls,summary.txt} \\
          ${prefix}/rseqc/gene_body_coverage/${prefix}.geneBodyCoverage.{txt,r,curves.png} \\
          ${prefix}/rseqc/read_gc/${prefix}.{GC.xls,GC_plot.r,GC_plot.png}

    touch ${prefix}/preseq/${prefix}.lc_extrap.txt \\
          ${prefix}/samtools/${prefix}.{flagstat,idxstats,stats} \\
          ${prefix}/qualimap/rnaseq_qc_results.txt \\
          ${prefix}/qualimap/qualimapReport.html \\
          ${prefix}/bigwig/${prefix}.bigWig
    touch "${prefix}/qualimap/raw_data_qualimapReport/coverage_profile_along_genes_(total).txt"
    ${bed ? "mkdir -p ${prefix}/rseqc/split_bam && touch ${prefix}/rseqc/split_bam/${prefix}.split_bam.txt" : ''}
    """
}
