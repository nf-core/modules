// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TIDDIT_SV {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        fasta: Path,
        fai: Path,
        bwa_index: Path?,
        tiddit_sv_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf"),
        ploidy: file("${prefix}.ploidies.tab"),
    )

    script:
    def args = tiddit_sv_args ?: ''
    prefix = output_prefix ?: id
    def bwa_command = bwa_index ? "[[ -d ${bwa_index} ]] && for i in ${bwa_index}/*; do [[ -f ${fasta} && ! \"\$i\" =~ .*\"${fasta}.\".* ]] && ln -s \$i ${fasta}.\${i##*.} || ln -s \$i .; done" : ""

    """
    ${bwa_command}

    tiddit \\
        --sv \\
        ${args} \\
        --threads ${task.cpus} \\
        --bam ${input} \\
        --ref ${fasta} \\
        -o ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" > ${prefix}.vcf
    echo "" > ${prefix}.ploidies.tab
    """
}
