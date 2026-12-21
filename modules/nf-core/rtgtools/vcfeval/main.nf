// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process RTGTOOLS_VCFEVAL {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/90/90aedb8d467f5c2b417c25647c8bdb7510b573f7b43cb1e0cca55af9e7f8a497/data'
        : 'community.wave.seqera.io/library/rtg-tools:3.13--e07d612e8d8be3b1'}"

    input:
    tuple val(meta), path(query_vcf), path(query_vcf_tbi), path(truth_vcf), path(truth_vcf_tbi), path(truth_bed), path(regions_bed)
    tuple val(meta2), path(sdf)

    output:
    tuple val(meta), path("*.tp.vcf.gz"), emit: tp_vcf, optional: true
    tuple val(meta), path("*.tp.vcf.gz.tbi"), emit: tp_tbi, optional: true
    tuple val(meta), path("*.fn.vcf.gz"), emit: fn_vcf, optional: true
    tuple val(meta), path("*.fn.vcf.gz.tbi"), emit: fn_tbi, optional: true
    tuple val(meta), path("*.fp.vcf.gz"), emit: fp_vcf, optional: true
    tuple val(meta), path("*.fp.vcf.gz.tbi"), emit: fp_tbi, optional: true
    tuple val(meta), path("*.tp-baseline.vcf.gz"), emit: baseline_vcf, optional: true
    tuple val(meta), path("*.tp-baseline.vcf.gz.tbi"), emit: baseline_tbi, optional: true
    tuple val(meta), path("*.baseline.vcf.gz"), emit: annotated_baseline_vcf, optional: true
    tuple val(meta), path("*.baseline.vcf.gz.tbi"), emit: annotated_baseline_tbi, optional: true
    tuple val(meta), path("*.calls.vcf.gz"), emit: annotated_calls_vcf, optional: true
    tuple val(meta), path("*.calls.vcf.gz.tbi"), emit: annotated_calls_tbi, optional: true
    tuple val(meta), path("*.output.vcf.gz"), emit: output_vcf, optional: true
    tuple val(meta), path("*.output.vcf.gz.tbi"), emit: output_tbi, optional: true
    tuple val(meta), path("*.snp_roc.tsv.gz"), emit: snp_roc, optional: true
    tuple val(meta), path("*.non_snp_roc.tsv.gz"), emit: non_snp_roc, optional: true
    tuple val(meta), path("*.weighted_roc.tsv.gz"), emit: weighted_roc, optional: true
    tuple val(meta), path("*.allele_snp_roc.tsv.gz"), emit: allele_snp_roc, optional: true
    tuple val(meta), path("*.allele_non_snp_roc.tsv.gz"), emit: allele_non_snp_roc, optional: true
    tuple val(meta), path("*.allele_weighted_roc.tsv.gz"), emit: allele_weighted_roc, optional: true
    tuple val(meta), path("*.summary.txt"), emit: summary, optional: true
    tuple val(meta), path("*.phasing.txt"), emit: phasing, optional: true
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

    rtg RTG_MEM=${avail_mem} vcfeval \\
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
    def args = task.ext.args ?: ""
    def prefix = task.ext.prefix ?: "${meta.id}"
    def matcher = args =~ ~/(?:--output-mode[=\s]+|(?:^|\s)-m\s+)(\S+)/
    def mode = matcher ? matcher[0][1] : "split"

    def gzipped = []
    def plain = []
    if (mode == "split") {
        gzipped += ["tp.vcf.gz", "fn.vcf.gz", "fp.vcf.gz", "tp-baseline.vcf.gz"]
    }
    if (mode == "annotate") {
        gzipped += ["baseline.vcf.gz", "calls.vcf.gz"]
    }
    if (mode in ["combine", "ga4gh"]) {
        gzipped += ["output.vcf.gz"]
    }
    if (mode in ["split", "annotate", "combine", "roc-only"]) {
        gzipped += ["snp_roc.tsv.gz", "non_snp_roc.tsv.gz", "weighted_roc.tsv.gz"]
        plain += ["summary.txt", "phasing.txt"]
    }
    if (mode in ["annotate", "combine", "roc-only"]) {
        gzipped += ["allele_snp_roc.tsv.gz", "allele_non_snp_roc.tsv.gz", "allele_weighted_roc.tsv.gz"]
    }
    def indexes = gzipped.findAll { f -> f.endsWith(".vcf.gz") }.collect { f -> f + ".tbi" }
    def commands = gzipped.collect { f -> "echo \"\" | gzip > ${prefix}.${f}" } + (indexes + plain).collect { f -> "touch ${prefix}.${f}" }

    """
    ${commands.join("\n    ")}
    """
}
