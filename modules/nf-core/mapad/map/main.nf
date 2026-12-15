// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAPAD_MAP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    // Supports only single-end or merged paired-end data
    record(
        id: String,
        reads: Path,
        index: List<Path>,
        mismatch_parameter: Float,
        double_stranded_library: Boolean,
        five_prime_overhang: Float,
        three_prime_overhang: Float,
        deam_rate_double_stranded: Float,
        deam_rate_single_stranded: Float,
        indel_rate: Float,
        mapad_map_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = mapad_map_args ?: ''
    def prefix = output_prefix ?: id

    def library_preparation = double_stranded_library ? 'double_stranded' : 'single_stranded'

    """
    INDEX=`find -L ./ -name "*.tbw" | sed 's/\\.tbw\$//'`

    mapad \\
        map \\
        ${args} \\
        --threads ${task.cpus} \\
        --reads ${reads} \\
        --reference \${INDEX} \\
        --output ${prefix}.bam \\
        -p ${mismatch_parameter} \\
        --library ${library_preparation} \\
        -f ${five_prime_overhang} \\
        -t ${three_prime_overhang} \\
        -d ${deam_rate_double_stranded} \\
        -s ${deam_rate_single_stranded} \\
        -i ${indel_rate}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
