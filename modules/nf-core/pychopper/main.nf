// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PYCHOPPER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: Path,
        pychopper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: file("*.out.fastq.gz"),
    )

    script:
    def args = pychopper_args ?: ''
    def prefix = output_prefix ?: id

    """
    pychopper \\
        ${args} \\
        -t ${task.cpus} \\
        ${fastq} \\
        ${prefix}.out.fastq

    gzip -f ${prefix}.out.fastq > ${prefix}.out.fastq.gz
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.out.fastq.gz
    """
}
