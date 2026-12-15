// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VERIFYBAMID_VERIFYBAMID2 {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        svd_ud: Path?,
        svd_mu: Path?,
        svd_bed: Path?,
        refvcf: Path?,
        references: Path,
        verifybamid_verifybamid2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        log: file("*.log", optional: true),
        ud: file("*.UD", optional: true),
        bed: file("*.bed", optional: true),
        mu: file("*.mu", optional: true),
        self_sm: file("*.selfSM", optional: true),
        ancestry: file("*.Ancestry", optional: true),
    )

    script:
    def args = verifybamid_verifybamid2_args ?: ''
    def prefix = output_prefix ?: id
    def args_list = args.tokenize()

    def bam_file = "${bam}.endsWith('.bam|.cram')" ? "--BamFile ${bam}" : ""

    def svd_args = (svd_ud?.baseName == svd_mu?.baseName && svd_ud?.baseName == svd_bed?.baseName)
        ? "--SVDPrefix ${svd_ud?.baseName ?: '[]'}"
        : "--UDPath ${svd_ud?.name ?: ''} --MeanPath ${svd_mu?.name ?: ''} --BedPath ${svd_bed?.name ?: ''}"
    def refvcf_args = "${refvcf}".endsWith(".vcf") ? "--RefVCF ${refvcf}" : ""

    def reference_args = "${references}" ==~ /.+((fasta)|(fa)|(fna))(\.gz)*$/
        ? "--Reference ${references}"
        : ''

    """
    verifybamid2 \\
        --NumThread ${task.cpus} \\
        ${svd_args} \\
        ${bam_file} \\
        ${refvcf_args} \\
        ${reference_args}  \\
        ${args_list.join(' ')} \\
        > ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.log
    touch ${prefix}.ud
    touch ${prefix}.bed
    touch ${prefix}.mu
    touch ${prefix}.selfSM
    touch ${prefix}.Ancestry
    """
}
