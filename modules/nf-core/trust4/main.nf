// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRUST4 {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean?,
        bam: Path?,
        reads: List<Path>,
        fasta: Path,
        vdj_reference: Path?,
        barcode_whitelist: Path?,
        cell_barcode_read: String?,
        umi_read: String?,
        read_format: String?,
        trust4_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: files("*.tsv"),
        airr_files: files("*_airr.tsv"),
        airr_tsv: file("${prefix}_airr.tsv"),
        report_tsv: files("*_report.tsv"),
        fasta: files("*.fa"),
        out: files("*.out"),
        fq: files("*.fq"),
        outs: files("**"),
    )

    script:
    def args = trust4_args ?: ''
    prefix = output_prefix ?: id
    def bam_mode = bam ? "-b ${bam}" : ''
    def single_end_mode = reads && single_end ? "-u ${reads.join(' ')}" : ''
    // reference is optional for fastq input
    def reference = vdj_reference ? "--ref ${vdj_reference}" : ""
    // separate forward from reverse pairs
    def pairs = reads.collate(2)
    def forward = pairs ? pairs.collect { pair -> pair[0] }.toList() : null
    def reverse = pairs && pairs.every { pair -> pair.size() == 2 } ? pairs.collect { pair -> pair[1] }.toList() : null
    def paired_end_mode = reads && (single_end == false) ? "-1 ${forward[0]} -2 ${reverse[0]}" : ''
    // read format is optional
    def readFormat = read_format ? "--readFormat ${read_format}" : ''
    // barcodeWhitelist is optional
    def barcodeWhitelist = barcode_whitelist ? "--barcodeWhitelist ${barcode_whitelist}" : ""
    // add barcode information if present
    if (cell_barcode_read) {
        if (cell_barcode_read == "R1") {
            barcode = "--barcode ${forward[0]}"
        }
        else if (cell_barcode_read == "R2") {
            barcode = "--barcode ${reverse[0]}"
        }
    }
    else {
        barcode = ''
    }
    // add umi information if present
    if (umi_read) {
        if (umi_read == "R1") {
            umi = "--UMI ${forward[0]}"
        }
        else if (umi_read == "R2") {
            umi = "--UMI ${reverse[0]}"
        }
    }
    else {
        umi = ''
    }

    """
    run-trust4 \\
        ${bam_mode} \\
        ${single_end_mode} \\
        ${paired_end_mode} \\
        ${barcode} \\
        ${readFormat} \\
        ${umi} \\
        -t ${task.cpus} \\
        -f ${fasta} \\
        -o ${prefix} \\
        ${reference} \\
        ${barcodeWhitelist} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}_airr.tsv
    touch ${prefix}_airr_align.tsv
    touch ${prefix}_report.tsv
    touch ${prefix}_assembled_reads.fa
    touch ${prefix}_annot.fa
    touch ${prefix}_cdr3.out
    touch ${prefix}_raw.out
    touch ${prefix}_final.out
    touch ${prefix}_toassemble.fq
    """
}
