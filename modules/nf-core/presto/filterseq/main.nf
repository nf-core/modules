// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PRESTO_FILTERSEQ {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        presto_filterseq_args: String?,
        presto_filterseq_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: file("*_quality-pass.fastq.gz"),
        logs: file("*_command_log.txt"),
        log_tab: file("*.tab"),
    )

    script:
    def args = presto_filterseq_args ?: ''
    def args2 = presto_filterseq_args2 ?: ''
    def prefix = output_prefix ?: id
    def log_prefix = reads.simpleName
    """
    FilterSeq.py quality \\
    -s ${reads} \\
    --outname ${prefix} \\
    --log ${log_prefix}.log \\
    --nproc ${task.cpus} \\
    ${args} > ${prefix}_command_log.txt

    ParseLog.py -l ${log_prefix}.log ${args2} -f ID QUALITY
   """

    stub:
    def prefix = output_prefix ?: id
    def log_prefix = reads.baseName.replaceFirst(/\.f(ast)?q$/, '')
    """
    touch ${prefix}_quality-pass.fastq.gz \\
        ${prefix}_command_log.txt \\
        ${log_prefix}.log \\
        ${log_prefix}_table.tab
    """
}
