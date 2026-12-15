// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_GERMLINECNVCALLER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        tsv: List<Path>,
        intervals: Path?,
        ploidy: Path?,
        model: Path?,
        gatk4_germlinecnvcaller_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cohortcalls: file("*-cnv-model/*-calls", type: 'dir', optional: true),
        cohortmodel: file("*-cnv-model/*-model", type: 'dir', optional: true),
        casecalls: file("*-cnv-calls/*-calls", type: 'dir', optional: true),
    )

    script:
    def args = gatk4_germlinecnvcaller_args ?: ''
    prefix = output_prefix ?: id
    def intervals_command = intervals ? "--intervals ${intervals}" : ""
    def ploidy_command = ploidy ? "--contig-ploidy-calls ${ploidy}" : ""
    def model_command = model ? "--model ${model}" : ""
    def input_list = tsv.collect { tsv_ -> "--input ${tsv_}" }.join(' ')
    def output_command = model ? "--output ${prefix}-cnv-calls" : "--output ${prefix}-cnv-model"

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK GermlineCNVCaller] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    export THEANO_FLAGS="base_compiledir=\$PWD"
    export PYTENSOR_FLAGS="base_compiledir=\$PWD"
    export MPLCONFIGDIR="\$PWD"
    export XDG_CACHE_HOME="\$PWD"
    export OMP_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        GermlineCNVCaller \\
        ${input_list} \\
        ${ploidy_command} \\
        ${output_command} \\
        --output-prefix ${prefix} \\
        ${args} \\
        ${intervals_command} \\
        ${model_command}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}-cnv-calls/${prefix}-calls
    mkdir -p ${prefix}-cnv-model/${prefix}-model
    mkdir -p ${prefix}-cnv-model/${prefix}-calls
    """
}
