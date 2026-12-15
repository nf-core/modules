// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WHATSHAP_PHASE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        bam: List<Path>,
        bai: List<Path>,
        pedigree: Path?,
        fasta: Path,
        fai: Path,
        whatshap_phase_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = whatshap_phase_args ?: ''
    def prefix = output_prefix ?: id
    def input_ped = pedigree ? "--ped ${pedigree}" : ""

    if ("${vcf}" == "${prefix}.vcf" || "${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    whatshap \\
        phase \\
        --output ${prefix}.vcf \\
        --reference ${fasta} \\
        ${args} \\
        ${input_ped} \\
        ${vcf} \\
        ${bam.join(' ')}

    bgzip \\
        -@ ${task.cpus} \\
        ${prefix}.vcf

    tabix -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = output_prefix ?: id

    if ("${vcf}" == "${prefix}.vcf" || "${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
