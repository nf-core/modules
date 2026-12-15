// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRODIGAL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genome: Path,
        output_format: String,
        prodigal_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gene_annotations: file("${prefix}.${output_format}.gz"),
        nucleotide_fasta: file("${prefix}.fna.gz"),
        amino_acid_fasta: file("${prefix}.faa.gz"),
        all_gene_annotations: file("${prefix}_all.txt.gz"),
    )

    script:
    def args = prodigal_args ?: ''
    prefix = output_prefix ?: id
    """
    pigz -cdf ${genome} | prodigal \\
        ${args} \\
        -f ${output_format} \\
        -d "${prefix}.fna" \\
        -o "${prefix}.${output_format}" \\
        -a "${prefix}.faa" \\
        -s "${prefix}_all.txt"

    pigz -nm ${prefix}.fna
    pigz -nm ${prefix}.${output_format}
    pigz -nm ${prefix}.faa
    pigz -nm ${prefix}_all.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.fna.gz
    echo "" | gzip > ${prefix}.${output_format}.gz
    echo "" | gzip > ${prefix}.faa.gz
    echo "" | gzip > ${prefix}_all.txt.gz
    """
}
