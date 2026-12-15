// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MULTIVCFANALYZER {
    tag "${fasta}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcfs: List<Path>,
        fasta: Path,
        snpeff_results: Path?,
        gff: Path?,
        gff_exclude: Path?,
        fasta_id: String,
        allele_freqs: Boolean,
        genotype_quality: Integer,
        coverage: Integer,
        homozygous_freq: Float,
        heterozygous_freq: Float,
        bgzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        full_alignment: file('*fullAlignment.fasta.gz'),
        info_txt: file('*info.txt'),
        snp_alignment: file('*snpAlignment.fasta.gz'),
        snp_genome_alignment: file('*snpAlignmentIncludingRefGenome.fasta.gz'),
        snpstatistics: file('*snpStatistics.tsv'),
        snptable: file('*snpTable.tsv'),
        snptable_snpeff: file('*snpTableForSnpEff.tsv'),
        snptable_uncertainty: file('*snpTableWithUncertaintyCalls.tsv'),
        structure_genotypes: file('*structureGenotypes.tsv'),
        structure_genotypes_nomissing: file('*structureGenotypes_noMissingData-Columns.tsv'),
        json: file('*MultiVCFAnalyzer.json'),
    )

    script:
    // def args = task.ext.args ?: '' // MultiVCFAnalyzer has strict and input ordering and all are mandatory. Deactivating $args to prevent breakage of input
    def args2 = bgzip_args ?: ''
    def prefix = output_prefix ?: fasta_id
    def cmd_snpeff_results = snpeff_results ? "${snpeff_results}" : "NA"
    def cmd_gff = gff ? "${gff}" : "NA"
    def cmd_allele_freqs = allele_freqs ? "T" : "F"
    def cmd_gff_exclude = gff_exclude ? "${gff}" : "NA"

    """
    multivcfanalyzer \\
        ${cmd_snpeff_results} \\
        ${fasta} \\
        ${cmd_gff} \\
        . \
        ${cmd_allele_freqs}  \\
        ${genotype_quality}  \\
        ${coverage}  \\
        ${homozygous_freq}  \\
        ${heterozygous_freq}  \\
        ${cmd_gff_exclude}  \\
        ${vcfs.toSorted().join(" ")}

    bgzip \\
        ${args2} \\
        fullAlignment.fasta snpAlignment.fasta snpAlignmentIncludingRefGenome.fasta

    for fn in fullAlignment.fasta.gz info.txt snpAlignment.fasta.gz snpAlignmentIncludingRefGenome.fasta.gz snpStatistics.tsv snpTable.tsv snpTableForSnpEff.tsv snpTableWithUncertaintyCalls.tsv structureGenotypes.tsv structureGenotypes_noMissingData-Columns.tsv MultiVCFAnalyzer.json; do
        mv \${fn} ${prefix}_\${fn}
    done
    """

    stub:
    def prefix = output_prefix ?: fasta_id
    """
    echo "" | gzip > ${prefix}_fullAlignment.fasta.gz
    touch ${prefix}_info.txt
    echo "" | gzip > ${prefix}_snpAlignment.fasta.gz
    echo "" | gzip > ${prefix}_snpAlignmentIncludingRefGenome.fasta.gz
    touch ${prefix}_snpStatistics.tsv
    touch ${prefix}_snpTable.tsv
    touch ${prefix}_snpTableForSnpEff.tsv
    touch ${prefix}_snpTableWithUncertaintyCalls.tsv
    touch ${prefix}_structureGenotypes.tsv
    touch ${prefix}_structureGenotypes_noMissingData-Columns.tsv
    touch ${prefix}_MultiVCFAnalyzer.json
    """
}
