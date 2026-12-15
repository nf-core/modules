// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARAPHASE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        config: Path?,
        paraphase_args: String?,
        bgzip_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.paraphase.json"),
        bam: file("*.paraphase.bam"),
        bai: file("*.paraphase.bam.bai"),
        vcf: files("${prefix}_paraphase_vcfs/*.vcf.gz", optional: true),
        vcf_index: files("${prefix}_paraphase_vcfs/*.vcf.gz.{csi,tbi}", optional: true),
    )

    script:
    def args = paraphase_args ?: ''
    def args2 = bgzip_args ?: ''
    def args3 = tabix_args ?: ''
    prefix = output_prefix ?: id
    def config_file = config ? "--config ${config}" : ""
    """
    paraphase \\
        ${args} \\
        --threads ${task.cpus} \\
        --bam ${bam} \\
        --reference ${fasta} \\
        --prefix ${prefix} \\
        ${config_file} \\
        --out .

    if compgen -G "${prefix}_paraphase_vcfs/*.vcf" > /dev/null; then
        for vcf in ${prefix}_paraphase_vcfs/*.vcf;
        do
            bgzip \\
                ${args2} \\
                --threads ${task.cpus} \\
                \$vcf;
            tabix \\
                ${args3} \\
                --threads ${task.cpus} \\
                \$vcf.gz;
        done
    fi
    """

    stub:
    def args3 = tabix_args ?: ''
    prefix = output_prefix ?: id

    def index = args3.contains('--csi') ? 'csi' : 'tbi'
    """
    mkdir ${prefix}_paraphase_vcfs

    touch ${prefix}.paraphase.json
    touch ${prefix}.paraphase.bam
    touch ${prefix}.paraphase.bam.bai
    echo "" | gzip > ${prefix}_paraphase_vcfs/${prefix}_stub.vcf.gz
    touch ${prefix}_paraphase_vcfs/${prefix}_stub.vcf.gz.${index}
    """
}
