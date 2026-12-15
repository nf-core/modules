// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBODETECTOR {
    tag id
    label 'process_medium'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        single_end: Boolean,
        fastq: List<Path>,
        length: Integer,
        ribodetector_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: files("*.nonrna*.fastq.gz"),
        log: file("*.log"),
    )

    script:
    def args = ribodetector_args ?: ''
    def prefix = output_prefix ?: id
    def ribodetector_bin = task.accelerator ? "ribodetector" : "ribodetector_cpu"
    def ribodetector_mem = task.accelerator ? "-m ${task.memory.toGiga()}" : ""
    def outputs = single_end ? "${prefix}.nonrna.fastq.gz" : "${prefix}.nonrna.1.fastq.gz ${prefix}.nonrna.2.fastq.gz"

    """
    ${ribodetector_bin} \\
        -i ${fastq.join(' ')} \\
        -o ${outputs} \\
        -l ${length} \\
        -t ${task.cpus} \\
        --log ${prefix}.log \\
        ${ribodetector_mem} \\
        ${args}
    """

    stub:
    def args = ribodetector_args ?: ''
    def prefix = output_prefix ?: id

    """
    echo ${args}

    echo "" | gzip > ${prefix}.nonrna.1.fastq.gz
    echo "" | gzip > ${prefix}.nonrna.2.fastq.gz
    touch ${prefix}.log
    """
}
