// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MIRTRACE_QC {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        mirtrace_config: Path?,
        mirtrace_species: String,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        html: file("*.html"),
        json: file("*.json"),
        tsv: files("*.tsv"),
        all_fa: files("qc_passed_reads.all.collapsed/*.{fa,fasta}"),
        rnatype_unknown_fa: files("qc_passed_reads.rnatype_unknown.collapsed/*.{fa,fasta}"),
    )

    script:
    def prefix = output_prefix ?: id
    // miRTrace names its collapsed FASTA files after the input read files. A single read file is
    // linked as <prefix>.fastq[.gz], so the FASTA files are named <prefix>.fasta; a config file
    // can use this name too. Several read files keep their names.
    def read_files = reads
    def linked_reads = read_files.size() == 1 ? "${prefix}.fastq${read_files[0].name.endsWith('.gz') ? '.gz' : ''}" : ''
    def link_reads = linked_reads ? "[ -e ${linked_reads} ] || ln -s ${reads.join(' ')} ${linked_reads}" : ''
    def mirtrace_mode = mirtrace_config ? "--config ${mirtrace_config}" : (linked_reads ?: read_files.join(' '))

    """
    ${link_reads}

    mirtrace qc  \\
        --species ${mirtrace_species} \\
        --write-fasta \\
        --output-dir . \\
        --force \\
        ${mirtrace_mode}
    """

    stub:
    def prefix = output_prefix ?: id
    // Mirror the real output names: miRTrace always writes 7 statistics TSV files and names the
    // collapsed FASTA files after the read files (without the FASTQ extension). A single read
    // file is linked as <prefix>.fastq[.gz], so its FASTA files are named <prefix>.fasta
    def read_files = reads
    def fasta_names = read_files.size() == 1 ? ["${prefix}.fasta"] : read_files.collect { read -> read.name.replaceFirst(/\.(fastq|fq)(\.gz)?$/, '') + '.fasta' }.toList()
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
