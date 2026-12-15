nextflow.enable.types = true

process LONGPHASE_MODCALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        snvs: Path?,
        fasta: Path,
        fai: Path,
        longphase_modcall_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
    )

    script:
    def args = longphase_modcall_args ?: ''
    def args2 = bgzip_args ?: ''
    def snv_file = snvs ? "--snp-file ${snvs}" : ''
    prefix = output_prefix ?: "${id}_modcall"
    """
    longphase \\
        modcall \\
        ${args} \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        -b ${bam} \\
        ${snv_file} \\
        -o ${prefix}

    bgzip \\
        --threads ${task.cpus} \\
        ${args2} \\
        ${prefix}.vcf
    """

    stub:
    prefix = output_prefix ?: "${id}_modcall"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
