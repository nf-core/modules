// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ARTIC_GUPPYPLEX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq_dir: Path,
        artic_guppyplex_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fastq: file("*.fastq.gz"),
    )

    script:
    def args = artic_guppyplex_args ?: ''
    def prefix = output_prefix ?: id
    """
    artic \\
        guppyplex \\
        ${args} \\
        --directory ${fastq_dir} \\
        --output ${prefix}.fastq

    pigz -p ${task.cpus} *.fastq
    """

    stub:
    def prefix = output_prefix ?: id
    """
    gzip() { pigz; }
    echo "" | gzip > ${prefix}.fastq.gz
    """
}
