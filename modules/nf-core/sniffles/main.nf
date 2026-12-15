// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SNIFFLES {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        index: Path?,
        genotype_vcf: Path?,
        regions: Path?,
        fasta: Path?,
        tandem_file: Path?,
        vcf_output: Boolean,
        snf_output: Boolean,
        sniffles_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz", optional: true),
        tbi: file("*.vcf.gz.tbi", optional: true),
        snf: file("*.snf", optional: true),
    )

    script:
    def args = sniffles_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""
    def tandem_repeats = tandem_file ? "--tandem-repeats ${tandem_file}" : ''
    def regions_bed = regions ? "--regions ${regions}" : ''
    def vcf = vcf_output ? "--vcf ${prefix}.vcf.gz" : ''
    def snf = snf_output ? "--snf ${prefix}.snf" : ''
    // Sniffles reads the sites file as plain text, so a compressed one is decompressed first (fritzsedlazeck/Sniffles#613)
    def decompress = genotype_vcf && genotype_vcf.name.endsWith('.gz') ? "bgzip -dc ${genotype_vcf} > ${prefix}.sites.vcf" : ''
    def genotype = genotype_vcf ? "--genotype-vcf ${genotype_vcf.name.endsWith('.gz') ? prefix + '.sites.vcf' : "${genotype_vcf}"}" : ''

    """
    ${decompress}
    sniffles \\
        --input ${input.join(' ')} \\
        ${reference} \\
        -t ${task.cpus} \\
        ${tandem_repeats} \\
        ${regions_bed} \\
        ${genotype} \\
        ${vcf} \\
        ${snf} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    def vcf = vcf_output ? "echo \"\" | gzip > ${prefix}.vcf.gz; touch ${prefix}.vcf.gz.tbi" : ''
    def snf = snf_output ? "touch ${prefix}.snf" : ''

    """
    ${vcf}
    ${snf}
    """
}
