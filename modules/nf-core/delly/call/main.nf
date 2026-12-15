// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DELLY_CALL {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        vcf: Path?,
        vcf_index: Path?,
        exclude_bed: Path?,
        fasta: Path,
        fai: Path,
        suffix: String,
        delly_call_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bcf: file("*.{bcf,vcf.gz}"),
        csi: file("*.{csi,tbi}")
    )

    script:
    def args = delly_call_args ?: ''
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: id

    def exclude = exclude_bed ? "--exclude ${exclude_bed}" : ""

    def bcf_output = suffix == "bcf" ? "--outfile ${prefix}.bcf" : ""
    def vcf_output = suffix == "vcf" ? "| bgzip ${args2} --threads ${task.cpus} --stdout > ${prefix}.vcf.gz && tabix ${prefix}.vcf.gz" : ""

    def genotype = vcf ? "--vcffile ${vcf}" : ""

    """
    delly \\
        call \\
        ${args} \\
        --threads ${task.cpus} \\
        ${bcf_output} \\
        --genome ${fasta} \\
        ${genotype} \\
        ${exclude} \\
        ${input} \\
        ${vcf_output}
    """

    stub:
    def prefix = output_prefix ?: id

    def bcf_output = suffix == "bcf" ? "touch ${prefix}.bcf && touch ${prefix}.bcf.csi" : ""
    def vcf_output = suffix == "vcf" ? "echo '' | gzip > ${prefix}.vcf.gz && touch ${prefix}.vcf.gz.tbi" : ""

    """
    ${bcf_output}
    ${vcf_output}
    """
}
