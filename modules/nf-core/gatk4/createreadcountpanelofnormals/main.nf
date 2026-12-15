// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_CREATEREADCOUNTPANELOFNORMALS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        counts: List<Path>,
        gatk4_createreadcountpanelofnormals_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pon: file("*.hdf5"),
    )

    script:
    def args = gatk4_createreadcountpanelofnormals_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = counts.collect { count -> "--input ${count}" }.join(" ")

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK CreateReadCountPanelOfNormals] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CreateReadCountPanelOfNormals \\
        ${args} \\
        ${input_list} \\
        --output ${prefix}.hdf5
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.hdf5
    """
}
