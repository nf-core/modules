// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_INTERVALLISTTOOLS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals: Path,
        gatk4_intervallisttools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        interval_list: files("*_split/*/*.interval_list"),
    )

    script:
    def args = gatk4_intervallisttools_args ?: ''
    def prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK IntervalListTools] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    mkdir ${prefix}_split

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        IntervalListTools \\
        --INPUT ${intervals} \\
        --OUTPUT ${prefix}_split \\
        --TMP_DIR . \\
        ${args}

    python3 <<CODE
    import glob, os
    # The following python code snippet rename the output files into different name to avoid overwriting or name conflict
    intervals = sorted(glob.glob("*_split/*/*.interval_list"))
    for i, interval in enumerate(intervals):
        (directory, filename) = os.path.split(interval)
        newName = os.path.join(directory, str(i + 1) + filename)
        os.rename(interval, newName)
    CODE
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}_split/temp_0001_of_6
    mkdir -p ${prefix}_split/temp_0002_of_6
    mkdir -p ${prefix}_split/temp_0003_of_6
    mkdir -p ${prefix}_split/temp_0004_of_6
    touch ${prefix}_split/temp_0001_of_6/1scattered.interval_list
    touch ${prefix}_split/temp_0002_of_6/2scattered.interval_list
    touch ${prefix}_split/temp_0003_of_6/3scattered.interval_list
    touch ${prefix}_split/temp_0004_of_6/4scattered.interval_list
    """
}
