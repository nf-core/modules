// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASUSA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        genome_size: String,
        depth_cutoff: String,
        rasusa_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files('*.fastq.gz'),
    )

    script:
    def args = rasusa_args ?: ''
    def prefix = output_prefix ?: id
    def output = single_end ? "--output ${prefix}.fastq.gz" : "--output ${prefix}_1.fastq.gz ${prefix}_2.fastq.gz"
    """
    rasusa \\
        ${args} \\
        --coverage ${depth_cutoff} \\
        --genome-size ${genome_size} \\
        --input ${reads.join(' ')} \\
        ${output}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}_1.fastq.gz
    if [ "${single_end}" == "false" ]; then
        echo "" | gzip > ${prefix}_2.fastq.gz
    fi
    """
}
