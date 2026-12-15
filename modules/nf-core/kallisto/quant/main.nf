// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.


nextflow.enable.types = true

process KALLISTO_QUANT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        index: Path,
        gtf: Path?,
        chromosomes: Path?,
        fragment_length: Integer?,
        fragment_length_sd: Integer?,
        kallisto_quant_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file(prefix),
        json_info: file("*.run_info.json"),
        log: file("*.log"),
    )

    script:
    def args = kallisto_quant_args ?: ''
    prefix = output_prefix ?: id
    def gtf_input = gtf ? "--gtf ${gtf}" : ''
    def chromosomes_input = chromosomes ? "--chromosomes ${chromosomes}" : ''

    def single_end_params = ''
    if (single_end) {
        if (!("${fragment_length}" ==~ /^\d+$/)) {
            error("fragment_length must be set and numeric for single-end data")
        }
        if (!("${fragment_length_sd}" ==~ /^\d+$/)) {
            error("fragment_length_sd must be set and numeric for single-end data")
        }
        single_end_params = "--single --fragment-length=${fragment_length} --sd=${fragment_length_sd}"
    }

    """
    mkdir -p ${prefix} && kallisto quant \\
            --threads ${task.cpus} \\
            --index ${index} \\
            ${gtf_input} \\
            ${chromosomes_input} \\
            ${single_end_params} \\
            ${args} \\
            -o ${prefix} \\
            ${reads.join(' ')} 2>| >(tee -a ${prefix}/kallisto_quant.log >&2)

    cp ${prefix}/kallisto_quant.log ${prefix}.log
    cp ${prefix}/run_info.json ${prefix}.run_info.json
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch ${prefix}.log
    touch ${prefix}.run_info.json
    """
}
