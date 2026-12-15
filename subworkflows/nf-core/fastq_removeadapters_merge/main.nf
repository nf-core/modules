// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

// both SE and PE
include { TRIMMOMATIC                         } from '../../../modules/nf-core/trimmomatic/main'
include { CUTADAPT                            } from '../../../modules/nf-core/cutadapt/main'
include { TRIMGALORE                          } from '../../../modules/nf-core/trimgalore/main'
include { BBMAP_BBDUK                         } from '../../../modules/nf-core/bbmap/bbduk/main'
include { LEEHOM                              } from '../../../modules/nf-core/leehom/main'
// both SE and PE, plus merging
include { FASTP                               } from '../../../modules/nf-core/fastp/main'
include { ADAPTERREMOVAL as ADAPTERREMOVAL_SE } from '../../../modules/nf-core/adapterremoval/main'
include { ADAPTERREMOVAL as ADAPTERREMOVAL_PE } from '../../../modules/nf-core/adapterremoval/main'
// helper module for concatenating adapterremoval paired-end processed reads
include { CAT_FASTQ                           } from '../../../modules/nf-core/cat/fastq/main'

workflow FASTQ_REMOVEADAPTERS_MERGE {
    take:
    ch_input_reads: Channel<ReadsSample>
    adapter_tool: String                // choose from: ["trimmomatic", "cutadapt", "trimgalore", "bbduk", "leehom", "fastp", "adapterremoval"]
    custom_adapters_file: Value<Path?>      // fasta, for bbduk or fastp, or txt, for adapterremoval
    save_merged: Boolean                // if true, will return the merged reads instead, for fastp and adapterremoval
    fastp_discard_trimmed_pass: Boolean // only for fastp
    fastp_save_trimmed_fail: Boolean    // only for fastp
    args: RemoveAdaptersArgs

    main:

    // Module outputs do not carry single_end, so it is joined back from the input
    ch_single_end = ch_input_reads.map { r -> record(id: r.id, single_end: r.single_end) }

    ch_processed_reads = channel.empty()
    ch_discarded_reads = channel.empty() // from trimmomatic, trimgalore, leehom, fastp, adapterremoval
    ch_log = channel.empty() // from trimmomatic, trimgalore, fastp
    ch_report = channel.empty() // from trimmomatic, trimgalore, fastp

    if (adapter_tool == "trimmomatic") {
        trimmed = TRIMMOMATIC(
            ch_input_reads.map { r -> r + args }
        )

        ch_processed_reads = trimmed
            .map { r -> record(id: r.id, reads: sortedByName(r.trimmed_reads)) }
            .join(ch_single_end, by: 'id')
        // one record per unpaired file, because paired reads output 2 unpaired files
        ch_discarded_reads = trimmed.flatMap { r -> r.unpaired_reads.collect { f -> record(id: r.id, reads: [f]) } }
        ch_log = trimmed.map { r -> record(id: r.id, logfile: [r.trim_log]) }
        ch_report = trimmed.map { r -> record(id: r.id, report: [r.summary]) }
    }
    else if (adapter_tool == "cutadapt") {
        cutadapt = CUTADAPT(
            ch_input_reads.map { r -> r + args }
        )

        ch_processed_reads = cutadapt
            .map { r -> record(id: r.id, reads: sortedByName(r.reads)) }
            .join(ch_single_end, by: 'id')
    }
    else if (adapter_tool == "trimgalore") {
        trimgalore = TRIMGALORE(
            ch_input_reads.map { r -> r + args }
        )

        ch_processed_reads = trimgalore
            .map { r -> record(id: r.id, reads: sortedByName(r.reads)) }
            .join(ch_single_end, by: 'id')
        ch_discarded_reads = trimgalore
            .filter { r -> !r.unpaired.isEmpty() }
            .map { r -> record(id: r.id, reads: sortedByName(r.unpaired)) }
        ch_log = trimgalore
            .filter { r -> !r.log.isEmpty() }
            .map { r -> record(id: r.id, logfile: sortedByName(r.log)) }
        ch_report = trimgalore.flatMap { r ->
            [r.html, r.zip]
                .findAll { files -> !files.isEmpty() }
                .collect { files -> record(id: r.id, report: sortedByName(files)) }
        }
    }
    else if (adapter_tool == "bbduk") {
        bbduk = BBMAP_BBDUK(
            ch_input_reads.combine(custom_adapters_file).map { r, adapters ->
                r + args + record(
                    contaminants: adapters != null ? [adapters] : null,
                    save_matched: false,
                    save_singletons: false,
                    save_stats: false,
                    save_hists: false,
                    save_kmers: false,
                    save_side: false,
                )
            }
        )

        ch_processed_reads = bbduk
            .map { r -> record(id: r.id, reads: sortedByName(r.reads)) }
            .join(ch_single_end, by: 'id')
    }
    else if (adapter_tool == "leehom") {
        leehom = LEEHOM(
            ch_input_reads.map { r -> r + args }
        )

        ch_processed_reads = leehom
            .join(ch_single_end, by: 'id')
            .map { r ->
                record(
                    id: r.id,
                    single_end: r.single_end,
                    reads: r.single_end ? [r.fq_pass] : [r.unmerged_r1_fq_pass, r.unmerged_r2_fq_pass],
                )
            }
        ch_discarded_reads = leehom.flatMap { r ->
            [r.fq_fail, r.unmerged_r1_fq_fail, r.unmerged_r2_fq_fail]
                .findAll { f -> f != null }
                .collect { f -> record(id: r.id, reads: [f]) }
        }
    }
    else if (adapter_tool == "fastp") {
        fastp = FASTP(
            ch_input_reads.combine(adapter_fasta: custom_adapters_file).map { r ->
                r + args + record(
                    discard_trimmed_pass: fastp_discard_trimmed_pass,
                    save_trimmed_fail: fastp_save_trimmed_fail,
                    save_merged: save_merged,
                )
            }
        )

        ch_processed_reads = fastp
            .filter { r -> !save_merged || r.reads_merged != null }
            .map { r ->
                record(id: r.id, reads: save_merged ? [r.reads_merged] : sortedByName(r.reads))
            }
            .join(ch_single_end, by: 'id')
        // one record per failed file, because paired reads have 3 fail files
        ch_discarded_reads = fastp.flatMap { r -> r.reads_fail.collect { f -> record(id: r.id, reads: [f]) } }
        ch_log = fastp.map { r -> record(id: r.id, logfile: [r.log]) }
        ch_report = fastp.map { r -> record(id: r.id, report: [r.html]) }
    }
    else if (adapter_tool == "adapterremoval") {
        ch_adapterremoval_input = ch_input_reads.combine(adapterlist: custom_adapters_file)

        adapterremoval_se = ADAPTERREMOVAL_SE(
            ch_adapterremoval_input
                .filter { r -> r.single_end }
                .map { r -> r + record(adapterremoval_args: args.adapterremoval_se_args) }
        )
        adapterremoval_pe = ADAPTERREMOVAL_PE(
            ch_adapterremoval_input
                .filter { r -> !r.single_end }
                .map { r -> r + record(adapterremoval_args: args.adapterremoval_pe_args) }
        )

        ch_single_processed = adapterremoval_se
            .filter { r -> r.singles_truncated != null }
            .map { r -> record(id: r.id, single_end: true, reads: [r.singles_truncated]) }

        if (save_merged) {
            // Each sample is one record, so its collapsed and truncated files are already grouped
            ch_concat_fastq = adapterremoval_pe
                .map { r ->
                    def reads = [r.collapsed, r.collapsed_truncated, r.singles_truncated].findAll { f -> f != null }.toList()
                    record(id: r.id, single_end: true, reads: reads)
                }
                .filter { r -> !r.reads.isEmpty() }

            ch_processed_reads = CAT_FASTQ(ch_concat_fastq)
                .map { r -> record(id: r.id, single_end: true, reads: sortedByName(r.reads)) }
                .mix(ch_single_processed)
        }
        else {
            ch_processed_reads = adapterremoval_pe
                .map { r -> record(id: r.id, single_end: false, reads: sortedByName(r.paired_truncated)) }
                .mix(ch_single_processed)
        }

        ch_discarded_reads = adapterremoval_se
            .mix(adapterremoval_pe)
            .filter { r -> r.discarded != null }
            .map { r -> record(id: r.id, reads: [r.discarded]) }
    }
    else {
        error('Please choose one of the available adapter removal and merging tools: ["trimmomatic", "cutadapt", "trimgalore", "bbduk", "leehom", "fastp", "adapterremoval"]')
    }

    emit:
    processed_reads: Channel<ProcessedReads> = ch_processed_reads
    discarded_reads: Channel<DiscardedReads> = ch_discarded_reads
    logfile: Channel<LogFiles> = ch_log
    report: Channel<ReportFiles> = ch_report
}

// Module outputs are globbed, so restore the R1, R2 order
def sortedByName(files: Iterable<Path>) -> List<Path> {
    return files.toSorted { f -> f.name }
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record RemoveAdaptersArgs {
    trimmomatic_args: String?
    trimmomatic_args2: String?
    cutadapt_args: String?
    trimgalore_args: String?
    bbmap_bbduk_args: String?
    leehom_args: String?
    fastp_args: String?
    adapterremoval_se_args: String?
    adapterremoval_pe_args: String?
}

record ProcessedReads {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record DiscardedReads {
    id: String
    reads: List<Path>
}

record LogFiles {
    id: String
    logfile: List<Path>
}

record ReportFiles {
    id: String
    report: List<Path>
}
