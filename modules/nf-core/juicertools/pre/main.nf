// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process JUICERTOOLS_PRE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pairs: Path,
        chromsizes: Path?,
        genome_id: String?,
        juicertools_pre_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hic: file("*.hic"),
    )

    script:
    if (genome_id && chromsizes) {
        log.error("Error: both genome_id and chromsizes provided to juicertools/pre! Only one of these may be specified.")
    }
    if (!genome_id && !chromsizes) {
        log.error("Error: neither genome_id nor chromsizes provided to juicertools/pre!")
    }
    def args = juicertools_pre_args ?: ''
    def prefix = output_prefix ?: id
    def input_genome = genome_id ?: chromsizes?.name
    """
    export _JAVA_OPTIONS="-Xms${task.memory.toMega().intdiv(4)}m -Xmx${task.memory.toGiga()}g"

    juicer_tools pre \\
        --threads ${task.cpus} \\
        ${args} \\
        ${pairs} \\
        ${prefix}.hic \\
        ${input_genome}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.hic
    """
}
