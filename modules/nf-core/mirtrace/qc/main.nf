// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process MIRTRACE_QC {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mirtrace:1.0.1--0':
        'quay.io/biocontainers/mirtrace:1.0.1--0' }"

    input:
    tuple val(meta), path(reads), path(mirtrace_config)
    val(mirtrace_species)

    output:
    tuple val(meta), path ("*.html")                                                , emit: html
    tuple val(meta), path ("*.json")                                                , emit: json
    tuple val(meta), path ("*.tsv")                                                 , emit: tsv
    tuple val(meta), path ("qc_passed_reads.all.collapsed/*.{fa,fasta}")            , emit: all_fa
    tuple val(meta), path ("qc_passed_reads.rnatype_unknown.collapsed/*.{fa,fasta}"), emit: rnatype_unknown_fa
    tuple val("${task.process}"), val('mirtrace'), eval("mirtrace -v"), emit: versions_mirtrace, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // miRTrace names its collapsed FASTA files after the input read files. A single read file is
    // linked as <prefix>.fastq[.gz], so the FASTA files are named <prefix>.fasta; a config file
    // can use this name too. Several read files keep their names.
    def read_files = [reads].flatten()
    def linked_reads = read_files.size() == 1 ? "${prefix}.fastq${read_files[0].name.endsWith('.gz') ? '.gz' : ''}" : ''
    def link_reads = linked_reads ? "[ -e ${linked_reads} ] || ln -s ${reads} ${linked_reads}" : ''
    def mirtrace_mode = mirtrace_config ? "--config ${mirtrace_config}" : (linked_reads ?: read_files.join(' '))

    """
    ${link_reads}

    mirtrace qc  \\
        --species ${mirtrace_species} \\
        --write-fasta \\
        --output-dir . \\
        --force \\
        ${args} \\
        ${mirtrace_mode}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Mirror the real output names: miRTrace always writes 7 statistics TSV files and names the
    // collapsed FASTA files after the read files (without the FASTQ extension). A single read
    // file is linked as <prefix>.fastq[.gz], so its FASTA files are named <prefix>.fasta
    def read_files = [reads].flatten()
    def fasta_names = read_files.size() == 1 ? ["${prefix}.fasta"] : read_files.collect { read -> read.name.replaceFirst(/\.(fastq|fq)(\.gz)?$/, '') + '.fasta' }
    """
    touch mirtrace-report.html
    touch mirtrace-results.json
    for stats in contamination_basic contamination_detailed length mirna-complexity phred qcstatus rnatype; do
        touch mirtrace-stats-\${stats}.tsv
    done

    mkdir -p qc_passed_reads.all.collapsed
    mkdir -p qc_passed_reads.rnatype_unknown.collapsed

    for fasta in ${fasta_names.join(' ')}; do
        touch qc_passed_reads.all.collapsed/\${fasta}
        touch qc_passed_reads.rnatype_unknown.collapsed/\${fasta}
    done
    """
}
