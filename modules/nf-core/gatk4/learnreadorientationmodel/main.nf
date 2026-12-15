// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_LEARNREADORIENTATIONMODEL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        f1r2: List<Path>,
        gatk4_learnreadorientationmodel_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        artifactprior: file("*.tar.gz"),
    )

    script:
    def args = gatk4_learnreadorientationmodel_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = f1r2.collect { f1r2_ -> "--input ${f1r2_}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK LearnReadOrientationModel] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        LearnReadOrientationModel \\
        ${input_list} \\
        --output ${prefix}.tar.gz \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.tar.gz
    """
}
