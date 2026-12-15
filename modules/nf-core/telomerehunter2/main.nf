// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TELOMEREHUNTER2 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        banding_file: Path?,
        telomerehunter2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        summary: file("*.telomerehunter2_summary.tsv", optional: true),
        tvr_top_contexts: file("*.telomerehunter2_TVR_top_contexts.tsv", optional: true),
        singletons: file("*.telomerehunter2_singletons.tsv", optional: true),
        file_index: file("*.telomerehunter2_files.txt"),
        outdir: file("*.telomerehunter2", type: 'dir'),
    )

    script:
    def args = telomerehunter2_args ?: ''
    def prefix = output_prefix ?: id
    def banding = banding_file ? "-b ${banding_file}" : ''
    """
    telomerehunter2 \\
        -ibt ${bam} \\
        -o ${prefix}.telomerehunter2 \\
        -p ${prefix} \\
        -c ${task.cpus} \\
        ${banding} \\
        ${args}

    find ${prefix}.telomerehunter2 -type f | sort > ${prefix}.telomerehunter2_files.txt
    find ${prefix}.telomerehunter2 -name '*summary.tsv' -exec cp {} ${prefix}.telomerehunter2_summary.tsv \\; -quit
    find ${prefix}.telomerehunter2 -name '*TVR_top_contexts.tsv' -exec cp {} ${prefix}.telomerehunter2_TVR_top_contexts.tsv \\; -quit
    find ${prefix}.telomerehunter2 -name '*singletons.tsv' -exec cp {} ${prefix}.telomerehunter2_singletons.tsv \\; -quit
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}.telomerehunter2/plots
    echo "PID	sample	tel_content	total_reads	intratelomeric_reads" > ${prefix}.telomerehunter2/summary.tsv
    echo "${prefix}	tumor	0	0	0" >> ${prefix}.telomerehunter2/summary.tsv
    echo "repeat	count" > ${prefix}.telomerehunter2/TVR_top_contexts.tsv
    echo "TTAGGG	0" >> ${prefix}.telomerehunter2/TVR_top_contexts.tsv
    echo "repeat	count" > ${prefix}.telomerehunter2/singletons.tsv
    echo "TTAGGG	0" >> ${prefix}.telomerehunter2/singletons.tsv
    find ${prefix}.telomerehunter2 -type f | sort > ${prefix}.telomerehunter2_files.txt
    cp ${prefix}.telomerehunter2/summary.tsv ${prefix}.telomerehunter2_summary.tsv
    cp ${prefix}.telomerehunter2/TVR_top_contexts.tsv ${prefix}.telomerehunter2_TVR_top_contexts.tsv
    cp ${prefix}.telomerehunter2/singletons.tsv ${prefix}.telomerehunter2_singletons.tsv
    """
}
