// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAST2Q {

    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastq: List<Path>,
        library: Path?,
        fast2q_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        count_matrix: file("${prefix}.csv"),
        stats: file("${prefix}_stats.csv"),
        read_summary: file("${prefix}_read_summary.png"),
        reads_per_feature: file("${prefix}_reads_per_feature.png"),
        library_qc: file("${prefix}_library_qc.png"),
        sample_correlation: file("${prefix}_sample_correlation.png", optional: true),
        multiqc: files("multiqc/*_mqc.json"),
    )

    script:
    def args = fast2q_args ?: ''
    prefix = output_prefix ?: id
    def input_file = fastq.size() == 1 ? "--input ${fastq[0]}" : ''
    def library_file = library ? "--features ${library}" : ''

    """
    export MPLCONFIGDIR=\$PWD
    2fast2q \\
        --output ./ \\
        --name ${prefix} \\
        --cpus ${task.cpus} \\
        --no-progress \\
        ${input_file} \\
        ${library_file} \\
        ${args}

    mv 2FAST2Q_output_*/${prefix}* .
    mv 2FAST2Q_output_*/multiqc .
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}.csv
    touch ${prefix}_stats.csv
    touch ${prefix}_read_summary.png
    touch ${prefix}_reads_per_feature.png
    touch ${prefix}_library_qc.png
    mkdir multiqc
    touch multiqc/${prefix}_fate_mqc.json
    touch multiqc/${prefix}_general_stats_mqc.json
    touch multiqc/${prefix}_library_mqc.json
    """
}
