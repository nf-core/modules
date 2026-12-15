// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRINITY {
    tag id
    label 'process_high'
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        trinity_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs reads, 'input*/*'

    output:
    record(
        id: id,
        transcript_fasta: file("*.fa.gz"),
        log: file("*.log"),
    )

    script:
    def args = trinity_args ?: ''
    def prefix = output_prefix ?: id

    def reads1 = []
    def reads2 = []

    if (single_end) {
        reads1 = reads
        reads_args = "--single ${reads1.join(',')}"
    }
    else {
        reads1 = (0..<reads.size()).findAll { ix -> ix % 2 == 0 }.collect { ix -> reads[ix] }.toList()
        reads2 = (0..<reads.size()).findAll { ix -> ix % 2 == 1 }.collect { ix -> reads[ix] }.toList()
        reads_args = "--left ${reads1.join(',')} --right ${reads2.join(',')}"
    }

    // --seqType argument, fasta or fastq. Exact pattern match .fasta or .fa suffix with optional .gz (gzip) suffix
    seqType_args = "${reads1[0]}" ==~ /(.*fasta(.gz)?$)|(.*fa(.gz)?$)/ ? "fa" : "fq"

    // Define the memory requirements. Trinity needs this as an option.
    def avail_mem = 7
    if (!task.memory) {
        log.info('[Trinity] Available memory not known - defaulting to 7GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toGiga() * 8).intdiv(10)
    }

    """
    # Note that Trinity needs the word 'trinity' in the outdir

    Trinity \\
        --seqType ${seqType_args} \\
        --max_memory ${avail_mem}G \\
        ${reads_args} \\
        --output ${prefix}_trinity \\
        --CPU ${task.cpus} \\
        ${args} \\
        | tee ${prefix}.log

    gzip \\
        -cf \\
        ${prefix}_trinity.Trinity.fasta \\
        > ${prefix}.fa.gz

    rm ${prefix}_trinity.Trinity.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fa
    gzip ${prefix}.fa
    touch ${prefix}.log
    """
}
