// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WHAMG {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fasta_fai: Path,
        whamg_args: String?,
        bgzip_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
        graph: file("*.txt", optional: true),
    )

    script:
    def args = whamg_args ?: ''
    def args2 = bgzip_args ?: ''
    def args3 = tabix_args ?: ''
    def prefix = output_prefix ?: id

    """
    whamg \\
        -x ${task.cpus} \\
        -f ${bam} \\
        -a ${fasta} \\
        ${args} \\
        | bgzip ${args2} --threads ${task.cpus} --stdout > ${prefix}.vcf.gz

        tabix ${args3} ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
