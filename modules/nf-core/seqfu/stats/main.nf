// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQFU_STATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    // stats can get one or more fasta or fastq files
    record(
        id: String,
        files: List<Path>,
        seqfu_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.tsv"),
        multiqc: file("*_mqc.txt"),
    )

    script:
    def args = seqfu_stats_args ?: ''
    def prefix = output_prefix ?: id
    """
    seqfu \\
        stats \\
        ${args} \\
        --multiqc ${prefix}_mqc.txt \\
        ${files.join(' ')} > ${prefix}.tsv
    """

    stub:
    def args = seqfu_stats_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.tsv
    touch ${prefix}_mqc.txt
    """
}
