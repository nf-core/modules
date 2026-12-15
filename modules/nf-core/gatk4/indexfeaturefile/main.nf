// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_INDEXFEATUREFILE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        feature_file: Path,
        gatk4_indexfeaturefile_args: String?
    )

    output:
    record(
        id: id,
        index: files("*.{tbi,idx}"),
    )

    script:
    def args = gatk4_indexfeaturefile_args ?: ''

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK IndexFeatureFile] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        IndexFeatureFile \\
        --input ${feature_file} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    """
    touch ${feature_file}.tbi
    touch ${feature_file}.idx
    """
}
