// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARAGRAPH_VCF2PARAGRAPH {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        fasta: Path,
        paragraph_vcf2paragraph_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        graph: file("*.json.gz"),
    )

    script:
    def args = paragraph_vcf2paragraph_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id

    """
    vcf2paragraph.py \\
        ${args} \\
        --reference-sequence ${fasta} \\
        ${vcf} \\
        ${prefix}.json

    bgzip --threads ${task.cpus} ${args2} ${prefix}.json
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.json.gz
    """
}
