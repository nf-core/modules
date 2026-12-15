// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FREEBAYES {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_1: Path,
        input_1_index: Path,
        input_2: Path?,
        input_2_index: Path?,
        target_bed: Path?,
        fasta: Path,
        fasta_fai: Path,
        samples: Path?,
        populations: Path?,
        cnv: Path?,
        freebayes_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = freebayes_args ?: ''
    def prefix = output_prefix ?: id
    def input = input_2 ? "${input_1} ${input_2}" : "${input_1}"
    def targets_file = target_bed ? "--target ${target_bed}" : ""
    def samples_file = samples ? "--samples ${samples}" : ""
    def populations_file = populations ? "--populations ${populations}" : ""
    def cnv_file = cnv ? "--cnv-map ${cnv}" : ""
    """
    freebayes \\
        -f ${fasta} \\
        ${targets_file} \\
        ${samples_file} \\
        ${populations_file} \\
        ${cnv_file} \\
        ${args} \\
        ${input} > ${prefix}.vcf
    bgzip ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
