// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PORECHOP_ABI {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        custom_adapters: Path?,
        porechop_abi_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*.fastq.gz"),
        log: file("*.log"),
    )

    script:
    def args = porechop_abi_args ?: ''
    def prefix = output_prefix ?: "${id}.porechop_abi"
    def adapters_list = custom_adapters ? "--custom_adapters ${custom_adapters}" : ""
    if ("${reads}" == "${prefix}.fastq.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    porechop_abi \\
        --input ${reads} \\
        ${adapters_list} \\
        --threads ${task.cpus} \\
        ${args} \\
        --output ${prefix}.fastq.gz \\
        | tee ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: "${id}.porechop_abi"
    """
    echo "" | gzip > ${prefix}.fastq.gz
    touch ${prefix}.log
    """
}
