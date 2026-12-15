// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RTGTOOLS_VCFEVAL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query_vcf: Path,
        query_vcf_tbi: Path?,
        truth_vcf: Path,
        truth_vcf_tbi: Path?,
        truth_bed: Path?,
        regions_bed: Path?,
        sdf: Path,
        rtgtools_vcfeval_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tp_vcf: file("*.tp.vcf.gz"),
        tp_tbi: file("*.tp.vcf.gz.tbi"),
        fn_vcf: file("*.fn.vcf.gz"),
        fn_tbi: file("*.fn.vcf.gz.tbi"),
        fp_vcf: file("*.fp.vcf.gz"),
        fp_tbi: file("*.fp.vcf.gz.tbi"),
        baseline_vcf: file("*.tp-baseline.vcf.gz"),
        baseline_tbi: file("*.tp-baseline.vcf.gz.tbi"),
        snp_roc: file("*.snp_roc.tsv.gz"),
        non_snp_roc: file("*.non_snp_roc.tsv.gz"),
        weighted_roc: file("*.weighted_roc.tsv.gz"),
        summary: file("*.summary.txt"),
        phasing: file("*.phasing.txt"),
    )

    script:
    def args = rtgtools_vcfeval_args ?: ""
    def prefix = output_prefix ?: id
    def bed_regions = regions_bed ? "--bed-regions=${regions_bed}" : ""
    def eval_regions = truth_bed ? "--evaluation-regions=${truth_bed}" : ""
    def truth_index = truth_vcf_tbi ? "" : "rtg index ${truth_vcf}"
    def query_index = query_vcf_tbi ? "" : "rtg index ${query_vcf}"
    def avail_mem = "${task.memory.toGiga()}G"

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
    def prefix = output_prefix ?: id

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
