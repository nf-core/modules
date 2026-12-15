// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RTGTOOLS_BNDEVAL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query_vcf: Path,
        query_vcf_tbi: Path,
        truth_vcf: Path,
        truth_vcf_tbi: Path,
        regions_bed: Path?,
        rtgtools_bndeval_args: String?,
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
        weighted_roc: file("*.weighted_roc.tsv.gz"),
        summary: file("*.summary.txt"),
    )

    script:
    def args = rtgtools_bndeval_args ?: ""
    def prefix = output_prefix ?: id
    def bed_regions = regions_bed ? "--bed-regions=${regions_bed}" : ""
    def avail_mem = "${task.memory.toGiga()}G"

    """
    rtg RTG_MEM=${avail_mem} bndeval \\
        ${args} \\
        --baseline=${truth_vcf} \\
        ${bed_regions} \\
        --calls=${query_vcf} \\
        --output=${prefix}

    cd ${prefix}/
    mv done progress ..
    for f in * ; do mv "\$f" "../${prefix}.\$f" ; done
    cd ..
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo | gzip > ${prefix}.tp.vcf.gz
    touch ${prefix}.tp.vcf.gz.tbi
    echo | gzip > ${prefix}.fn.vcf.gz
    touch ${prefix}.fn.vcf.gz.tbi
    echo | gzip > ${prefix}.fp.vcf.gz
    touch ${prefix}.fp.vcf.gz.tbi
    echo | gzip > ${prefix}.tp-baseline.vcf.gz
    touch ${prefix}.tp-baseline.vcf.gz.tbi
    echo | gzip > ${prefix}.weighted_roc.tsv.gz
    touch ${prefix}.summary.txt
    """
}
