// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNIPPY_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        reference: Path,
        snippy_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tab: file("${prefix}/${prefix}.tab"),
        csv: file("${prefix}/${prefix}.csv"),
        html: file("${prefix}/${prefix}.html"),
        vcf: file("${prefix}/${prefix}.vcf"),
        bed: file("${prefix}/${prefix}.bed"),
        gff: file("${prefix}/${prefix}.gff"),
        bam: file("${prefix}/${prefix}.bam"),
        bai: file("${prefix}/${prefix}.bam.bai"),
        log: file("${prefix}/${prefix}.log"),
        aligned_fa: file("${prefix}/${prefix}.aligned.fa"),
        consensus_fa: file("${prefix}/${prefix}.consensus.fa"),
        consensus_subs_fa: file("${prefix}/${prefix}.consensus.subs.fa"),
        raw_vcf: file("${prefix}/${prefix}.raw.vcf"),
        filt_vcf: file("${prefix}/${prefix}.filt.vcf"),
        vcf_gz: file("${prefix}/${prefix}.vcf.gz"),
        vcf_csi: file("${prefix}/${prefix}.vcf.gz.csi"),
        txt: file("${prefix}/${prefix}.txt"),
    )

    script:
    def args = snippy_run_args ?: ''
    prefix = output_prefix ?: id
    def read_inputs = single_end ? "--se ${reads[0]}" : "--R1 ${reads[0]} --R2 ${reads[1]}"
    """
    snippy \\
        ${args} \\
        --cpus ${task.cpus} \\
        --ram ${task.memory} \\
        --outdir ${prefix} \\
        --reference ${reference} \\
        --prefix ${prefix} \\
        ${read_inputs}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}/
    touch ${prefix}/${prefix}.tab
    touch ${prefix}/${prefix}.csv
    touch ${prefix}/${prefix}.html
    touch ${prefix}/${prefix}.vcf
    touch ${prefix}/${prefix}.bed
    touch ${prefix}/${prefix}.gff
    touch ${prefix}/${prefix}.bam
    touch ${prefix}/${prefix}.bam.bai
    touch ${prefix}/${prefix}.log
    touch ${prefix}/${prefix}.aligned.fa
    touch ${prefix}/${prefix}.consensus.fa
    touch ${prefix}/${prefix}.consensus.subs.fa
    touch ${prefix}/${prefix}.raw.vcf
    touch ${prefix}/${prefix}.filt.vcf
    echo "" | gzip > ${prefix}/${prefix}.vcf.gz
    touch ${prefix}/${prefix}.vcf.gz.csi
    touch ${prefix}/${prefix}.txt
    """
}
