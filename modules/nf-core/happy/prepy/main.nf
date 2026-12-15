// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAPPY_PREPY {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        bed: Path?,
        fasta: Path,
        fasta_fai: Path,
        happy_prepy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        preprocessed_vcf: file('*.vcf.gz'),
    )

    script:
    def args = happy_prepy_args ?: ''
    def prefix = output_prefix ?: id
    def restrict_region = bed ? "-R ${bed}" : ""
    """
    pre.py \\
        ${args} \\
        ${restrict_region} \\
        --reference ${fasta} \\
        --threads ${task.cpus} \\
        ${vcf} \\
        ${prefix}.vcf.gz

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz

    """
}
