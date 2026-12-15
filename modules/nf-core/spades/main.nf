// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SPADES {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        illumina: List<Path>,
        pacbio: List<Path>?,
        nanopore: List<Path>?,
        yml: Path?,
        hmm: Path?,
        spades_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        scaffolds: file("*.scaffolds.fa.gz", optional: true),
        contigs: file("*.contigs.fa.gz", optional: true),
        transcripts: file("*.transcripts.fa.gz", optional: true),
        gene_clusters: file("*.gene_clusters.fa.gz", optional: true),
        gfa: file("*.assembly.gfa.gz", optional: true),
        warnings: file("*.warnings.log", optional: true),
        log: file("*.spades.log"),
    )

    script:
    def args = spades_args ?: ''
    def prefix = output_prefix ?: id
    def maxmem = task.memory.toGiga()
    def illumina_reads = illumina ? (single_end ? "-s ${illumina.join(' ')}" : "-1 ${illumina[0]} -2 ${illumina[1]}") : ""
    def pacbio_reads = pacbio ? "--pacbio ${pacbio.join(' ')}" : ""
    def nanopore_reads = nanopore ? "--nanopore ${nanopore.join(' ')}" : ""
    def custom_hmms = hmm ? "--custom-hmms ${hmm}" : ""
    def reads = yml ? "--dataset ${yml}" : "${illumina_reads} ${pacbio_reads} ${nanopore_reads}"
    """
    spades.py \\
        ${args} \\
        --threads ${task.cpus} \\
        --memory ${maxmem} \\
        ${custom_hmms} \\
        ${reads} \\
        -o ./
    mv spades.log ${prefix}.spades.log

    if [ -f scaffolds.fasta ]; then
        mv scaffolds.fasta ${prefix}.scaffolds.fa
        gzip -n ${prefix}.scaffolds.fa
    fi
    if [ -f contigs.fasta ]; then
        mv contigs.fasta ${prefix}.contigs.fa
        gzip -n ${prefix}.contigs.fa
    fi
    if [ -f transcripts.fasta ]; then
        mv transcripts.fasta ${prefix}.transcripts.fa
        gzip -n ${prefix}.transcripts.fa
    fi
    if [ -f assembly_graph_with_scaffolds.gfa ]; then
        mv assembly_graph_with_scaffolds.gfa ${prefix}.assembly.gfa
        gzip -n ${prefix}.assembly.gfa
    fi

    if [ -f gene_clusters.fasta ]; then
        mv gene_clusters.fasta ${prefix}.gene_clusters.fa
        gzip -n ${prefix}.gene_clusters.fa
    fi

    if [ -f warnings.log ]; then
        mv warnings.log ${prefix}.warnings.log
    fi
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.scaffolds.fa.gz
    echo "" | gzip > ${prefix}.contigs.fa.gz
    echo "" | gzip > ${prefix}.transcripts.fa.gz
    echo "" | gzip > ${prefix}.gene_clusters.fa.gz
    echo "" | gzip > ${prefix}.assembly.gfa.gz
    touch ${prefix}.spades.log
    touch ${prefix}.warnings.log
    """
}
