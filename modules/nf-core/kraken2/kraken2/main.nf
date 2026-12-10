// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process KRAKEN2_KRAKEN2 {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ec/ec5af88da27c32c52b667af2af67ce76ffc96715c1a40e0f4ab72dd87623adfa/data'
        : 'community.wave.seqera.io/library/kraken2_coreutils_pigz:b111fc3860b64b23'}"

    input:
    tuple val(meta), path(reads)
    tuple val(meta2), path(db)
    val save_output_fastqs
    val save_reads_assignment

    output:
    tuple val(meta), path("${prefix}.classified{,_1,_2}.fastq.gz")  , optional:true, emit: classified_reads_fastq
    tuple val(meta), path("${prefix}.unclassified{,_1,_2}.fastq.gz"), optional:true, emit: unclassified_reads_fastq
    tuple val(meta), path("${prefix}.kraken2.classifiedreads.txt")  , optional:true, emit: classified_reads_assignment
    tuple val(meta), path("${prefix}.kraken2.report.txt")           , emit: report
    tuple val("${task.process}"), val('kraken2'), eval('kraken2 --version 2>&1 | head -1 | sed "s/^.*Kraken version //; s/ .*//"'), topic: versions, emit: versions_kraken2
    tuple val("${task.process}"), val('pigz'), eval('pigz --version 2>&1 | sed "s/pigz //g"'), topic: versions, emit: versions_pigz

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def paired       = meta.single_end ? "" : "--paired"
    def classified   = meta.single_end ? "${prefix}.classified.fastq"   : "${prefix}.classified#.fastq"
    def unclassified = meta.single_end ? "${prefix}.unclassified.fastq" : "${prefix}.unclassified#.fastq"
    def classified_option = save_output_fastqs ? "--classified-out \"${classified}\"" : ""
    def unclassified_option = save_output_fastqs ? "--unclassified-out \"${unclassified}\"" : ""
    def readclassification_option = save_reads_assignment ? "--output \"${prefix}.kraken2.classifiedreads.txt\"" : "--output /dev/null"
    def output_fastqs = meta.single_end ? "\"${prefix}\".{classified,unclassified}.fastq" : "\"${prefix}\".{classified,unclassified}_{1,2}.fastq"
    def compress_reads_command = save_output_fastqs ? "pigz -n -p $task.cpus $args2 ${output_fastqs}" : ""
    def read_files = reads instanceof List ? reads : [reads]
    def reads_option = read_files.collect { read -> "\"${read.name}\"" }.join(' ')
    def output_fastq_prefixes = ["${prefix}.classified", "${prefix}.unclassified"]
    if (save_output_fastqs && read_files.any { read -> output_fastq_prefixes.any { output_prefix -> read.name.startsWith(output_prefix) } }) {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }

    """
    kraken2 \\
        --db "${db.name}" \\
        --threads $task.cpus \\
        --report "${prefix}.kraken2.report.txt" \\
        $unclassified_option \\
        $classified_option \\
        $readclassification_option \\
        $paired \\
        $args \\
        $reads_option

    $compress_reads_command
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def output_fastqs = meta.single_end ? "\"${prefix}\".{classified,unclassified}.fastq.gz" : "\"${prefix}\".{classified,unclassified}_{1,2}.fastq.gz"
    def read_files = reads instanceof List ? reads : [reads]
    def output_fastq_prefixes = ["${prefix}.classified", "${prefix}.unclassified"]
    if (save_output_fastqs && read_files.any { read -> output_fastq_prefixes.any { output_prefix -> read.name.startsWith(output_prefix) } }) {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }

    """
    touch "${prefix}.kraken2.report.txt"
    if [ "$save_output_fastqs" == "true" ]; then
        for fastq in ${output_fastqs}; do
            echo "" | gzip > "\$fastq"
        done
    fi
    if [ "$save_reads_assignment" == "true" ]; then
        touch "${prefix}.kraken2.classifiedreads.txt"
    fi
    """

}
