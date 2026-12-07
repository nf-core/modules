// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process RTGTOOLS_VCFEVAL {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dc/dca5ba13b7ec38bf7cacf00a33517b9080067bea638745c05d50a4957c75fc2e/data':
        'community.wave.seqera.io/library/rtg-tools:3.13--3465421f1b0be0ce' }"

    input:
    tuple val(meta), path(query_vcf), path(query_vcf_tbi), path(truth_vcf), path(truth_vcf_tbi), path(truth_bed), path(regions_bed)
    tuple val(meta2), path(sdf)

    output:
    tuple val(meta), path("*.tp.vcf.gz")                , emit: tp_vcf                , optional: true
    tuple val(meta), path("*.tp.vcf.gz.tbi")            , emit: tp_tbi                , optional: true
    tuple val(meta), path("*.fn.vcf.gz")                , emit: fn_vcf                , optional: true
    tuple val(meta), path("*.fn.vcf.gz.tbi")            , emit: fn_tbi                , optional: true
    tuple val(meta), path("*.fp.vcf.gz")                , emit: fp_vcf                , optional: true
    tuple val(meta), path("*.fp.vcf.gz.tbi")            , emit: fp_tbi                , optional: true
    tuple val(meta), path("*.tp-baseline.vcf.gz")       , emit: baseline_vcf          , optional: true
    tuple val(meta), path("*.tp-baseline.vcf.gz.tbi")   , emit: baseline_tbi          , optional: true
    tuple val(meta), path("*.baseline.vcf.gz")          , emit: annotated_baseline_vcf, optional: true
    tuple val(meta), path("*.baseline.vcf.gz.tbi")      , emit: annotated_baseline_tbi, optional: true
    tuple val(meta), path("*.calls.vcf.gz")             , emit: annotated_calls_vcf   , optional: true
    tuple val(meta), path("*.calls.vcf.gz.tbi")         , emit: annotated_calls_tbi   , optional: true
    tuple val(meta), path("*.output.vcf.gz")            , emit: output_vcf            , optional: true
    tuple val(meta), path("*.output.vcf.gz.tbi")        , emit: output_tbi            , optional: true
    tuple val(meta), path("*.snp_roc.tsv.gz")           , emit: snp_roc               , optional: true
    tuple val(meta), path("*.non_snp_roc.tsv.gz")       , emit: non_snp_roc           , optional: true
    tuple val(meta), path("*.weighted_roc.tsv.gz")      , emit: weighted_roc          , optional: true
    tuple val(meta), path("*.allele_snp_roc.tsv.gz")    , emit: allele_snp_roc        , optional: true
    tuple val(meta), path("*.allele_non_snp_roc.tsv.gz"), emit: allele_non_snp_roc    , optional: true
    tuple val(meta), path("*.allele_weighted_roc.tsv.gz"), emit: allele_weighted_roc  , optional: true
    tuple val(meta), path("*.summary.txt")              , emit: summary               , optional: true
    tuple val(meta), path("*.phasing.txt")              , emit: phasing               , optional: true
    tuple val("${task.process}"), val('rtgtools'), eval("rtg version | sed 's/Product: RTG Tools //; q'"), topic: versions, emit: versions_rtgtools


    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ""
    def prefix = task.ext.prefix ?: "${meta.id}"
    def bed_regions = regions_bed ? "--bed-regions=${regions_bed}" : ""
    def eval_regions = truth_bed ? "--evaluation-regions=${truth_bed}" : ""
    def truth_index = truth_vcf_tbi ? "" : "rtg index ${truth_vcf}"
    def query_index = query_vcf_tbi ? "" : "rtg index ${query_vcf}"
    def avail_mem = task.memory.toGiga() + "G"

    """
    ${truth_index}
    ${query_index}

    rtg RTG_MEM=$avail_mem vcfeval \\
        ${args} \\
        --baseline=${truth_vcf} \\
        ${bed_regions} \\
        ${eval_regions} \\
        --calls=${query_vcf} \\
        --output=output \\
        --template=${sdf} \\
        --threads=${task.cpus}

    cd output/
    mv done progress ..
    for f in * ; do mv "\$f" "../${prefix}.\$f" ; done
    cd ..
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo "" | gzip > ${prefix}.tp.vcf.gz
    touch ${prefix}.tp.vcf.gz.tbi
    echo "" | gzip > ${prefix}.fn.vcf.gz
    touch ${prefix}.fn.vcf.gz.tbi
    echo "" | gzip > ${prefix}.fp.vcf.gz
    touch ${prefix}.fp.vcf.gz.tbi
    echo "" | gzip > ${prefix}.tp-baseline.vcf.gz
    touch ${prefix}.tp-baseline.vcf.gz.tbi
    echo "" | gzip > ${prefix}.snp_roc.tsv.gz
    echo "" | gzip > ${prefix}.non_snp_roc.tsv.gz
    echo "" | gzip > ${prefix}.weighted_roc.tsv.gz
    touch ${prefix}.summary.txt
    touch ${prefix}.phasing.txt
    """
}
