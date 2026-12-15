// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process T1K_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        input: List<Path>,
        fasta: Path,
        cordinates: Path?,
        barcodes: Path?,
        barcodewhitelist: Path?,
        t1k_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        genotype_tsv: file("*_genotype.tsv"),
        allele_tsv: file("*_allele.tsv"),
        allele_vcf: file("*_allele.vcf"),
        candidate_reads: files("*_candidate*.fq", optional: true),
        aligned_reads_single: file("*_aligned.fa", optional: true),
        aligned_reads_paired: files("*_aligned_{1,2}.fa", optional: true),
        barcode_tsv: file("*_barcode_expr.tsv", optional: true),
        barcode_candidate: file("*_candidate_bc.fa", optional: true),
        barcode_aligned: file("*_aligned_bc.fa", optional: true),
    )

    script:
    def args = t1k_run_args ?: ''
    def prefix = output_prefix ?: id
    // Upstream staged one file as a Path, whose toString() is its name and whose size() is its size in bytes,
    // and several files as a list rendered space-separated; these keep both behaviours on a List<Path>.
    def is_bam = input.join(' ').endsWith('.bam')
    def input_size = input.size() == 1 ? input[0].size() : input.size()
    def input_args = ""
    if (is_bam) {
        // BAM input
        input_args = "-b ${input.join(' ')}"
    }
    else if (single_end) {
        // Single-end FASTQ
        input_args = "-u ${input.join(' ')}"
    }
    else if (!single_end && input_size == 2) {
        // Paired-end FASTQ
        input_args = "-1 ${input[0]} -2 ${input[1]}"
    }
    else if (!single_end && input_size == 1) {
        // Interleaved FASTQ
        input_args = "-i ${input.join(' ')}"
    }
    else {
        error("Invalid input files for sample ${id}. Please provide either a BAM file, single-end FASTQ, paired-end FASTQ (2 files), or interleaved FASTQ.")
    }
    def cordinates_args = cordinates && is_bam ? "-c ${cordinates}" : ''
    def barcodes_args = barcodes ? "--barcode ${barcodes}" : ''
    def barcodewhitelist_args = barcodewhitelist ? "--barcodeWhiteList ${barcodewhitelist} " : ''
    """
    run-t1k \\
        ${args} \\
        -t ${task.cpus} \\
        -o ${prefix} \\
        -f ${fasta} \\
        ${input_args} \\
        ${cordinates_args} \\
        ${barcodes_args} \\
        ${barcodewhitelist_args}
    """

    stub:
    def args = t1k_run_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}_genotype.tsv
    touch ${prefix}_allele.tsv
    touch ${prefix}_candidate_1.fq
    touch ${prefix}_candidate_2.fq
    touch ${prefix}_aligned_1.fa
    touch ${prefix}_aligned_2.fa
    touch ${prefix}_allele.vcf
    touch ${prefix}_barcode_expr.tsv
    touch ${prefix}_aligned_bc.fa
    touch ${prefix}_candidate_bc.fa
    """
}
