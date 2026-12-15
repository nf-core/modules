// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CATPACK_READS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        contigs: Path,
        database: Path,
        taxonomy: Path,
        bins: Set<Path>?,
        bam_aligned: Path?,
        bam_unaligned: Path?,
        contig2classification: Path?,
        bin2classification: Path?,
        unclassified2classification: Path?,
        proteins: Path?,
        diamond_alignment: Path?,
        mode: String,
        catpack_reads_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bins, 'bins/'

    output:
    record(
        id: id,
        rat_log: file("${prefix}.log"),
        complete_abundance: file("*.complete.abundance.txt"),
        contig_abundance: file("*.contig.abundance.txt"),
        read2classification: file("*.read2classification.txt"),
        alignment_diamond: files("*.alignment.diamond"),
        contig2classification: file("*.contig2classification.txt"),
        cat_log: file("*.CAT.log"),
        orf2lca: files("*.ORF2LCA.txt"),
        faa: file("*.predicted_proteins.faa"),
        gff: file("*.predicted_proteins.gff"),
        unmapped_diamond: file("*_unmapped.alignment.diamond"),
        unmapped_fasta: file("*_unmapped.fasta"),
        unmapped2classification: file("*.unmapped2classification.txt"),
    )

    script:
    def args = catpack_reads_args ?: ''
    prefix = output_prefix ?: id
    def insert_reads = single_end ? "--read_file1 ${reads.join(' ')}" : "--read_file1 ${reads[0]} --read_file2 ${reads[1]}"
    def insert_bins = bins ? "--bin_fasta bins/" : ''
    def insert_bam_aligned = bam_aligned ? "-bam1 ${bam_aligned}" : ''
    def insert_bam_unaligned = bam_unaligned ? "--alignment_unmapped ${bam_unaligned}" : ''
    def insert_c2c = contig2classification ? "--c2c ${contig2classification}" : ''
    def insert_b2c = bin2classification ? "--b2c ${bin2classification}" : ''
    def insert_u2c = unclassified2classification ? "--u2c ${unclassified2classification}" : ''
    def insert_proteins = proteins ? "--proteins_fasta ${proteins}" : ''
    def insert_diamond_alignment = diamond_alignment ? "--diamond_alignment ${diamond_alignment}" : ''
    """
    CAT_pack reads \\
        ${insert_reads} \\
        ${args} \\
        -d ${database} \\
        -c ${contigs} \\
        -t ${taxonomy} \\
        -m ${mode} \\
        -o ${prefix} \\
        ${insert_bins} \\
        ${insert_bam_aligned} \\
        ${insert_bam_unaligned} \\
        ${insert_c2c} \\
        ${insert_b2c} \\
        ${insert_u2c} \\
        ${insert_proteins} \\
        ${insert_diamond_alignment}
    """

    stub:
    def args = catpack_reads_args ?: ''
    prefix = output_prefix ?: id
    def insert_reads = single_end ? "--read_file1 ${reads.join(' ')}" : "--read_file1 ${reads[0]} --read_file2 ${reads[1]}"
    def insert_bins = bins ? "-b-bin_fasta ${bins}" : ''
    def insert_bam_aligned = bam_aligned ? "-bam1 ${bam_aligned}" : ''
    def insert_bam_unaligned = bam_unaligned ? "--alignment_unmapped ${bam_unaligned}" : ''
    def insert_c2c = contig2classification ? "--c2c ${contig2classification}" : ''
    def insert_b2c = bin2classification ? "--b2c ${bin2classification}" : ''
    def insert_u2c = unclassified2classification ? "--u2c ${unclassified2classification}" : ''
    def insert_proteins = proteins ? "--proteins_fasta ${proteins}" : ''
    def insert_diamond_alignment = diamond_alignment ? "--diamond_alignment ${diamond_alignment}" : ''
    """
    echo "    CAT_pack reads \\
        ${insert_reads} \\
        ${args} \\
        -d ${database} \\
        -c ${contigs} \\
        -t ${taxonomy} \\
        -m ${mode} \\
        -o ${prefix}.txt \\
        ${insert_bins} \\
        ${insert_bam_aligned} \\
        ${insert_bam_unaligned} \\
        ${insert_c2c} \\
        ${insert_b2c} \\
        ${insert_u2c} \\
        ${insert_proteins} \\
        ${insert_diamond_alignment}"

    touch ${prefix}.CAT.alignment.diamond
    touch ${prefix}.CAT.contig2classification.txt
    touch ${prefix}.CAT.log
    touch ${prefix}.CAT.ORF2LCA.txt
    touch ${prefix}.CAT.predicted_proteins.faa
    touch ${prefix}.CAT.predicted_proteins.gff
    touch ${prefix}.complete.abundance.txt
    touch ${prefix}.contig.abundance.txt
    touch ${prefix}.contigs.fasta.test_1.fastq.gz.bwamem.sorted
    touch ${prefix}.log
    touch ${prefix}.read2classification.txt
    touch ${prefix}.unclassified_unmapped.alignment.diamond
    touch ${prefix}.unclassified_unmapped.fasta
    touch ${prefix}.unmapped2classification.txt
    """
}
