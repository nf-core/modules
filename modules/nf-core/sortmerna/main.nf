// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SORTMERNA {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>?,
        fastas: List<Path>,
        index: Path?,
        sortmerna_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reads: files("*non_rRNA.fastq.gz", optional: true),
        log: file("*.log", optional: true),
        index: file("idx", type: 'dir', optional: true),
    )

    script:
    def args = sortmerna_args ?: ''
    def prefix = output_prefix ?: id

    def index_only = args.contains('--index 1') ? true : false
    def skip_index = args.contains('--index 0') ? true : false
    def paired_cmd = ''
    def reads_args = ''
    def out2_cmd = ''
    def mv_cmd = ''
    def reads_input = ''
    def refs_input = (skip_index && index) ? "--idx-dir ${index}" : ''

    if (!index_only) {
        reads_args = '--aligned rRNA_reads --fastx --other non_rRNA_reads'
        reads_input = reads.collect { r -> "--reads ${r}" }.join(' ')
        def n_fastq = reads.size()
        if (n_fastq == 1) {
            mv_cmd = """
            mv non_rRNA_reads.f*q.gz ${prefix}.non_rRNA.fastq.gz
            mv rRNA_reads.log ${prefix}.sortmerna.log
            """
        }
        else {
            mv_cmd = """
            mv non_rRNA_reads_fwd.f*q.gz ${prefix}_1.non_rRNA.fastq.gz
            mv non_rRNA_reads_rev.f*q.gz ${prefix}_2.non_rRNA.fastq.gz
            mv rRNA_reads.log ${prefix}.sortmerna.log
            """
            paired_cmd = "--paired_in"
            out2_cmd = "--out2"
        }
    }
    """
    sortmerna \\
        ${'--ref ' + fastas.join(' --ref ')} \\
        ${refs_input} \\
        ${reads_input} \\
        --threads ${task.cpus} \\
        --workdir . \\
        ${reads_args} \\
        ${paired_cmd} \\
        ${out2_cmd} \\
        ${args}

    ${mv_cmd}
    """

    stub:
    def args = sortmerna_args ?: ''
    def prefix = output_prefix ?: id

    def index_only = args.contains('--index 1') ? true : false
    def mv_cmd = ''

    if (!index_only) {
        def n_fastq = reads.size()
        if (n_fastq == 1) {
            mv_cmd = "echo | gzip > ${prefix}.non_rRNA.fastq.gz"
        }
        else {
            mv_cmd = """
            echo "" | gzip > ${prefix}_1.non_rRNA.fastq.gz
            echo "" | gzip > ${prefix}_2.non_rRNA.fastq.gz
            """
        }
    }
    """
    ${mv_cmd}
    mkdir -p idx
    touch ${prefix}.sortmerna.log
    """
}
