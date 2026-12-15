// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRUVARI_BENCH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        truth_vcf: Path,
        truth_tbi: Path,
        bed: Path?,
        fasta: Path,
        fai: Path,
        truvari_bench_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fn_vcf: file("*.fn.vcf.gz"),
        fn_tbi: file("*.fn.vcf.gz.tbi"),
        fp_vcf: file("*.fp.vcf.gz"),
        fp_tbi: file("*.fp.vcf.gz.tbi"),
        tp_base_vcf: file("*.tp-base.vcf.gz"),
        tp_base_tbi: file("*.tp-base.vcf.gz.tbi"),
        tp_comp_vcf: file("*.tp-comp.vcf.gz"),
        tp_comp_tbi: file("*.tp-comp.vcf.gz.tbi"),
        summary: file("*.summary.json"),
        log: file("*.log.txt"),
    )

    script:
    def args = truvari_bench_args ?: ''
    def prefix = output_prefix ?: id
    def regions = bed ? "--includebed ${bed}" : ""

    """
    truvari bench \\
        --base ${truth_vcf} \\
        --comp ${vcf} \\
        --reference ${fasta} \\
        --output ${prefix} \\
        ${regions} \\
        ${args}

    mv ${prefix}/fn.vcf.gz          ./${prefix}.fn.vcf.gz
    mv ${prefix}/fn.vcf.gz.tbi      ./${prefix}.fn.vcf.gz.tbi
    mv ${prefix}/fp.vcf.gz          ./${prefix}.fp.vcf.gz
    mv ${prefix}/fp.vcf.gz.tbi      ./${prefix}.fp.vcf.gz.tbi
    mv ${prefix}/tp-base.vcf.gz     ./${prefix}.tp-base.vcf.gz
    mv ${prefix}/tp-base.vcf.gz.tbi ./${prefix}.tp-base.vcf.gz.tbi
    mv ${prefix}/tp-comp.vcf.gz     ./${prefix}.tp-comp.vcf.gz
    mv ${prefix}/tp-comp.vcf.gz.tbi ./${prefix}.tp-comp.vcf.gz.tbi
    mv ${prefix}/summary.json       ./${prefix}.summary.json
    mv ${prefix}/log.txt            ./${prefix}.log.txt

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fn.vcf.gz
    touch ${prefix}.fn.vcf.gz.tbi
    echo "" | gzip > ${prefix}.fp.vcf.gz
    touch ${prefix}.fp.vcf.gz.tbi
    echo "" | gzip > ${prefix}.tp-base.vcf.gz
    touch ${prefix}.tp-base.vcf.gz.tbi
    echo "" | gzip > ${prefix}.tp-comp.vcf.gz
    touch ${prefix}.tp-comp.vcf.gz.tbi
    touch ${prefix}.summary.json
    touch ${prefix}.log.txt
    """
}
