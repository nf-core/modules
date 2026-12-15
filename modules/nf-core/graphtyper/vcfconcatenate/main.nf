// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRAPHTYPER_VCFCONCATENATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: List<Path>,
        graphtyper_vcfconcatenate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        tbi: file("${prefix}.vcf.gz.tbi"),
    )

    script:
    def args = graphtyper_vcfconcatenate_args ?: ''
    prefix = output_prefix ?: id
    if (vcf.collect { f -> f.name }.join(' ') == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def input_vcfs = vcf.collate(1000).collect { vcf_file -> vcf_file.join(' ') }.toList() // Batching needed because if there are too many VCFs the shell cannot run the command
    def commands = (0..<input_vcfs
        .size())
        .collect { index ->
            "graphtyper vcf_concatenate ${input_vcfs[index]} ${args} --output=${prefix}_subset_${index}.vcf.gz"
        }
        .join('\n    ')
    """
    # Run each batch of VCFs
    ${commands}

    # Combine the VCF for each batch into a single output VCF
    graphtyper vcf_concatenate \\
        ${prefix}_subset_*.vcf.gz \\
        ${args} \\
        --write_tbi \\
        --output=${prefix}.vcf.gz

    # Delete batch VCFs
    rm ${prefix}_subset_*.vcf.gz
    """

    stub:
    prefix = output_prefix ?: id
    if (vcf.collect { f -> f.name }.join(' ') == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
