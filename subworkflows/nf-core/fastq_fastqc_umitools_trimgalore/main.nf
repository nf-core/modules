// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Read QC, UMI extraction and trimming

nextflow.enable.types = true

include { FASTQC           } from '../../../modules/nf-core/fastqc/main'
include { UMITOOLS_EXTRACT } from '../../../modules/nf-core/umitools/extract/main'
include { TRIMGALORE       } from '../../../modules/nf-core/trimgalore/main'

workflow FASTQ_FASTQC_UMITOOLS_TRIMGALORE {
    take:
    reads: Channel<ReadsSample>
    skip_fastqc: Boolean
    with_umi: Boolean
    skip_umi_extract: Boolean
    skip_trimming: Boolean
    umi_discard_read: Integer
    min_trimmed_reads: Integer
    args: TrimArgs

    main:
    if (!skip_fastqc) {
        ch_fastqc = FASTQC(
            reads.map { r -> r + args }
        )
    }
    else {
        ch_fastqc = channel.empty()
    }

    if (with_umi && !skip_umi_extract) {
        ch_umi = UMITOOLS_EXTRACT(
            reads.map { r -> r + args }
        )

        ch_trimmer_reads = ch_umi
            .join(reads.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: sortedByName(r.reads)) }

        if (umi_discard_read in [1, 2]) {
            def keep_index = umi_discard_read % 2

            ch_trimmer_reads = ch_trimmer_reads.map { r ->
                r.single_end ? r : r + record(single_end: true, reads: [r.reads[keep_index]])
            }
        }
    }
    else {
        ch_umi = channel.empty()
        ch_trimmer_reads = reads
    }

    if (!skip_trimming) {
        trimmed = TRIMGALORE(
            ch_trimmer_reads.map { r -> r + args }
        )

        // Filter FastQ files based on minimum trimmed read count after adapter trimming
        ch_num_trimmed_reads = trimmed.map { r ->
            def num_reads = r.log.isEmpty()
                ? (min_trimmed_reads as Float) + 1
                : getTrimGaloreReadsAfterFiltering(sortedByName(r.log)[-1])
            r + record(num_reads: num_reads)
        }

        ch_trim_reads = ch_num_trimmed_reads
            .filter { r -> r.num_reads >= (min_trimmed_reads as Float) }
            .join(ch_trimmer_reads.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: sortedByName(r.reads)) }

        ch_trim = ch_num_trimmed_reads.map { r ->
            record(id: r.id, unpaired: r.unpaired, html: r.html, zip: r.zip, log: r.log, json: r.json, read_count: r.num_reads)
        }
    }
    else {
        ch_trim_reads = ch_trimmer_reads
        ch_trim = channel.empty()
    }

    emit:
    reads: Channel<TrimmedReads> = ch_trim_reads
    fastqc: Channel<TrimFastqc> = ch_fastqc
    umi: Channel<TrimUmi> = ch_umi.map { r -> record(id: r.id, reads: sortedByName(r.reads), log: r.log) }
    trim: Channel<TrimReport> = ch_trim
}

// Module outputs are globbed, so restore the R1, R2 order
def sortedByName(files: Iterable<Path>) -> List<Path> {
    return files.toSorted { f -> f.name }
}

// Parses the TrimGalore log to get the total number of reads after trimming
def getTrimGaloreReadsAfterFiltering(log_file: Path) -> Float {
    def total_reads = 0.0
    def filtered_reads = 0.0
    log_file.text
        .readLines()
        .each { line ->
            def total_reads_matcher = line =~ /([\d\.]+)\ssequences processed in total/
            def filtered_reads_matcher = line =~ /shorter than the length cutoff[^:]+:\s*([\d\.]+)/
            if (total_reads_matcher) {
                total_reads = total_reads_matcher[0][1].toFloat()
            }
            if (filtered_reads_matcher) {
                filtered_reads = filtered_reads_matcher[0][1].toFloat()
            }
        }
    return total_reads - filtered_reads
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record TrimArgs {
    fastqc_args: String?
    umitools_extract_args: String?
    trimgalore_args: String?
}

record TrimmedReads {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record TrimFastqc {
    id: String
    html: Set<Path>
    zip: Set<Path>
}

record TrimUmi {
    id: String
    reads: List<Path>
    log: Path
}

record TrimReport {
    id: String
    unpaired: Set<Path>
    html: Set<Path>
    zip: Set<Path>
    log: Set<Path>
    json: Set<Path>
    read_count: Float
}
