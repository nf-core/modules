// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SVDSS_CALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        sfs: Path,
        fasta: Path,
        svdss_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
    )

    script:
    def args = svdss_call_args ?: ''
    prefix = output_prefix ?: id
    """
    SVDSS call \\
        --threads ${task.cpus} \\
        --reference ${fasta} \\
        --bam ${bam} \\
        --sfs ${sfs} \\
        ${args} \\
        | bgzip -@ ${task.cpus} -c > ${prefix}.vcf.gz
    """

    stub:
    def args = svdss_call_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    echo "" | gzip > ${prefix}.vcf.gz
    """
}
