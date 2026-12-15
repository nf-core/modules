// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_BEDTOINTERVALLIST {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        dict: Path,
        arguments_file: Path?,
        picard_bedtointervallist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        intervallist: file('*.intervallist'),
    )

    script:
    def args = picard_bedtointervallist_args ?: ''
    def prefix = output_prefix ?: id
    def args_file = arguments_file ? "--arguments_file ${arguments_file}" : ""
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard BedToIntervalList] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        BedToIntervalList \\
        --INPUT ${bed} \\
        --OUTPUT ${prefix}.intervallist \\
        --SEQUENCE_DICTIONARY ${dict} \\
        --TMP_DIR . \\
        ${args_file} \\
        ${args}
    """

    stub:
    def args = picard_bedtointervallist_args ?: ''
    def prefix = output_prefix ?: id
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard BedToIntervalList] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    def args_file = arguments_file ? "--arguments_file ${arguments_file}" : ""
    """
    echo "picard \\
        -Xmx${avail_mem}M \\
        BedToIntervalList \\
        --INPUT ${bed} \\
        --OUTPUT ${prefix}.intervallist \\
        --SEQUENCE_DICTIONARY ${dict} \\
        --TMP_DIR . \\
        ${args_file} \\
        ${args}"

    touch ${prefix}.intervallist
    """
}
