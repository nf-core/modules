// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EXPANSIONHUNTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fasta_fai: Path,
        variant_catalog: Path,
        expansionhunter_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        json: file("*.json.gz"),
        bam: file("*_realigned.bam"),
    )

    script:
    def args = expansionhunter_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id

    """
    ExpansionHunter \\
        ${args} \\
        --threads ${task.cpus} \\
        --reads ${bam} \\
        --output-prefix ${prefix} \\
        --reference ${fasta} \\
        --variant-catalog ${variant_catalog}

    bgzip --threads ${task.cpus} ${args2} ${prefix}.vcf
    bgzip --threads ${task.cpus} ${args2} ${prefix}.json

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    echo "" | gzip > ${prefix}.json.gz
    touch ${prefix}_realigned.bam

    """
}
