// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLNEXUS {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gvcfs: List<Path>,
        custom_config: Path?,
        bed: Path?,
        glnexus_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bcf: file("*.bcf"),
    )

    script:
    def args = glnexus_args ?: ''
    def prefix = output_prefix ?: id
    def regions = bed ? "--bed ${bed}" : ""

    // Make list of GVCFs to merge
    def input = gvcfs.collect { vcf -> "${vcf}" }
    def avail_mem = 3
    if (!task.memory) {
        log.info('[Glnexus] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = task.memory.toGiga()
    }
    """
    glnexus_cli \\
        --threads ${task.cpus} \\
        --mem-gbytes ${avail_mem} \\
        ${regions} \\
        ${args} \\
        ${input.join(' ')} \\
        > ${prefix}.bcf
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bcf
    """
}
