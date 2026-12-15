// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_VARIANTFILTRATION {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        fasta: Path,
        fai: Path,
        dict: Path,
        gzi: Path?,
        gatk4_variantfiltration_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.tbi"),
    )

    script:
    def args = gatk4_variantfiltration_args ?: ''
    def prefix = output_prefix ?: id

    // Infer .dict file name that gatk expects, even if ends in .fasta.gz
    def dict_name = fasta.baseName
    if (dict_name ==~ /^.*\.(fasta|fna|fa)$/) {
        dict_name = dict_name.replaceAll(/\.(fasta|fna|fa)$/, "")
    }
    dict_name = "${dict_name}.dict"

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK VariantFiltration] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    # Make sure the .dict file is named correctly
    if [[ ${dict_name} != ${dict} ]]; then
        ln -s ${dict} ${dict_name}
    fi

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        VariantFiltration \\
        --variant ${vcf} \\
        --output ${prefix}.vcf.gz \\
        --reference ${fasta} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
