// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_CNNSCOREVARIANTS {
    tag id
    label 'process_low'

    //Conda is not supported at the moment: https://github.com/broadinstitute/gatk/issues/7811
    container "quay.io/nf-core/gatk:4.5.0.0"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        aligned_input: Path?,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        architecture: Path?,
        weights: Path?,
        gatk4_cnnscorevariants_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*cnn.vcf.gz"),
        tbi: file("*cnn.vcf.gz.tbi"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("GATK4_CNNSCOREVARIANTS module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def args = gatk4_cnnscorevariants_args ?: ''
    def prefix = output_prefix ?: id
    def aligned_input_cmd = aligned_input ? "--input ${aligned_input}" : ""
    def interval_command = intervals ? "--intervals ${intervals}" : ""
    def architecture_cmd = architecture ? "--architecture ${architecture}" : ""
    def weights_cmd = weights ? "--weights ${weights}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK CnnScoreVariants] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    export THEANO_FLAGS="base_compiledir=\$PWD"

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CNNScoreVariants \\
        --variant ${vcf} \\
        --output ${prefix}.cnn.vcf.gz \\
        --reference ${fasta} \\
        ${interval_command} \\
        ${aligned_input_cmd} \\
        ${architecture_cmd} \\
        ${weights_cmd} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.cnn.vcf.gz
    touch ${prefix}.cnn.vcf.gz.tbi
    """
}
