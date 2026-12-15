// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_CONCORDANCE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        vcf_tbi: Path,
        truth: Path,
        truth_tbi: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        gatk4_concordance_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file('*.tsv'),
        tpfn: file("*.tpfn.vcf"),
        tpfp: file("*.tpfp.vcf"),
    )

    script:
    def args = gatk4_concordance_args ?: ''
    def prefix = output_prefix ?: id
    def bed = intervals ? "--intervals ${intervals}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK Concordance] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        Concordance \\
        -R ${fasta} \\
        -eval ${vcf} \\
        --truth ${truth} \\
        --summary ${prefix}.summary.tsv \\
        -tpfn ${prefix}.tpfn.vcf \\
        -tpfp ${prefix}.tpfp.vcf \\
        ${bed} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.summary.tsv
    touch ${prefix}.tpfp.vcf
    touch ${prefix}.tpfn.vcf
    """
}
