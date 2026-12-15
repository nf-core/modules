// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { FASTQ_QC_STATS as PRE_STATS        } from '../fastq_qc_stats/main'
include { FASTQ_QC_STATS as POST_STATS       } from '../fastq_qc_stats/main'
include { FASTQ_PREPROCESS_SEQKIT            } from '../fastq_preprocess_seqkit/main'
include { UMITOOLS_EXTRACT                   } from '../../../modules/nf-core/umitools/extract/main'
include { FASTQ_REMOVEADAPTERS_MERGE         } from '../fastq_removeadapters_merge/main'
include { FASTQ_COMPLEXITY_FILTER            } from '../fastq_complexity_filter/main'
include { BBMAP_CLUMPIFY                     } from '../../../modules/nf-core/bbmap/clumpify/main'
include { FASTQ_DECONTAMINATE_DEACON_HOSTILE } from '../fastq_decontaminate_deacon_hostile/main'
include { CAT_FASTQ                          } from '../../../modules/nf-core/cat/fastq/main'

workflow FASTQ_SHORTREADS_PREPROCESS_QC {
    take:
    ch_reads: Channel<ReadsSample>
    skip_fastqc: Boolean
    skip_seqfu_check: Boolean
    skip_seqfu_stats: Boolean
    skip_seqkit_stats: Boolean
    skip_seqtk_comp: Boolean
    skip_seqkit_sana_pair: Boolean
    skip_seqkit_seq: Boolean
    skip_seqkit_replace: Boolean
    skip_seqkit_rmdup: Boolean
    skip_umitools_extract: Boolean
    umi_discard_read: Integer                            // 0, 1 or 2
    skip_adapterremoval: Boolean
    adapter_tool: String                                 // choose from: ["trimmomatic", "cutadapt", "trimgalore", "bbduk", "leehom", "fastp", "adapterremoval"]
    custom_adapters_file: Value<Path?>                       // fasta, for bbduk or fastp, or txt, for adapterremoval
    save_merged: Boolean                                 // if true, will return the merged reads instead, for fastp and adapterremoval
    fastp_discard_trimmed_pass: Boolean                  // only for fastp
    fastp_save_trimmed_fail: Boolean                     // only for fastp
    skip_complexity_filtering: Boolean
    complexity_filter_tool: String                       // choose from: ["prinseqplusplus", "bbduk", "fastp"]
    skip_deduplication: Boolean
    skip_decontamination: Boolean
    ch_decontamination_fasta: Channel<FastaSample>?
    ch_decontamination_reference: Channel<HostileReference>?
    decontamination_index_name: String?
    decontamination_tool: String                         // 'hostile' or 'deacon'
    skip_final_concatenation: Boolean
    args: ShortreadsPreprocessArgs

    main:
    pre_stats = PRE_STATS(
        ch_reads,
        skip_fastqc,
        skip_seqfu_check,
        skip_seqfu_stats,
        skip_seqkit_stats,
        skip_seqtk_comp,
        args,
    )

    ch_preprocessed = FASTQ_PREPROCESS_SEQKIT(
        ch_reads,
        skip_seqkit_sana_pair,
        skip_seqkit_seq,
        skip_seqkit_replace,
        skip_seqkit_rmdup,
        args,
    )

    if (!skip_umitools_extract) {
        extracted = UMITOOLS_EXTRACT(
            ch_preprocessed.map { r -> r + args }
        )

        ch_umi_log = extracted.map { r -> record(id: r.id, log: r.log) }

        ch_umi_reads = extracted
            .join(ch_preprocessed.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: sortedByName(r.reads)) }

        ch_after_umi = ch_umi_reads.map { r ->
            r.single_end || !(umi_discard_read in [1, 2])
                ? r
                : record(id: r.id, single_end: true, reads: [r.reads[umi_discard_read % 2]])
        }
    }
    else {
        ch_umi_log = channel.empty()
        ch_after_umi = ch_preprocessed
    }

    if (!skip_adapterremoval) {
        adapterremoval = FASTQ_REMOVEADAPTERS_MERGE(
            ch_after_umi,
            adapter_tool,
            custom_adapters_file,
            save_merged,
            fastp_discard_trimmed_pass,
            fastp_save_trimmed_fail,
            args + record(
                bbmap_bbduk_args: args.adapterremoval_bbduk_args,
                fastp_args: args.adapterremoval_fastp_args,
            ),
        )
        ch_adapterremoval_discarded_reads = adapterremoval.discarded_reads
        ch_adapterremoval_logfile = adapterremoval.logfile
        ch_adapterremoval_report = adapterremoval.report
        ch_after_adapters = adapterremoval.processed_reads.map { r -> record(id: r.id, single_end: r.single_end, reads: r.reads) }
    }
    else {
        ch_adapterremoval_discarded_reads = channel.empty()
        ch_adapterremoval_logfile = channel.empty()
        ch_adapterremoval_report = channel.empty()
        ch_after_adapters = ch_after_umi
    }

    if (!skip_complexity_filtering) {
        complexity = FASTQ_COMPLEXITY_FILTER(
            ch_after_adapters,
            complexity_filter_tool,
            record(prinseqplusplus_args: args.prinseqplusplus_args, bbmap_bbduk_args: args.complexity_bbduk_args, fastp_args: args.complexity_fastp_args),
        )
        ch_complexity_filter = complexity.map { r -> record(id: r.id, log: r.log, report: r.report) }
        ch_after_complexity = complexity
            .join(ch_after_adapters, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: sortedByName(r.filtered_reads)) }
    }
    else {
        ch_complexity_filter = channel.empty()
        ch_after_complexity = ch_after_adapters
    }

    if (!skip_deduplication) {
        clumped = BBMAP_CLUMPIFY(
            ch_after_complexity.map { r -> r + args }
        )

        ch_clumpify_log = clumped.map { r -> record(id: r.id, log: r.log) }

        ch_after_dedup = clumped
            .join(ch_after_complexity.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: sortedByName(r.reads)) }
    }
    else {
        ch_clumpify_log = channel.empty()
        ch_after_dedup = ch_after_complexity
    }

    if (!skip_decontamination) {
        decontaminated = FASTQ_DECONTAMINATE_DEACON_HOSTILE(
            ch_after_dedup,
            ch_decontamination_fasta,
            ch_decontamination_reference,
            decontamination_index_name,
            decontamination_tool,
            args,
        )
        ch_decontamination = decontaminated.samples
        ch_hostile_reference = decontaminated.reference
        ch_after_decontamination = decontaminated.samples
            .join(ch_after_dedup, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: sortedByName(r.fastq_filtered)) }
    }
    else {
        ch_decontamination = channel.empty()
        ch_hostile_reference = channel.empty()
        ch_after_decontamination = ch_after_dedup
    }

    if (!skip_final_concatenation) {
        // Every sample appears once, so upstream's groupTuple and flatten are no-ops
        concatenated = CAT_FASTQ(
            ch_after_decontamination
                .filter { r -> (r.single_end && r.reads.size() > 1) || (!r.single_end && r.reads.size() > 2) }
        )

        ch_final_reads = concatenated
            .join(ch_after_decontamination.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: sortedByName(r.reads)) }
            .mix(
                ch_after_decontamination.filter { r ->
                    !((r.single_end && r.reads.size() > 1) || (!r.single_end && r.reads.size() > 2))
                }
            )
    }
    else {
        ch_final_reads = ch_after_decontamination
    }

    post_stats = POST_STATS(
        ch_final_reads,
        skip_fastqc,
        skip_seqfu_check,
        skip_seqfu_stats,
        skip_seqkit_stats,
        skip_seqtk_comp,
        args,
    )

    emit:
    reads: Channel<ProcessedReads> = ch_final_reads
    pre_stats: Channel<QcStats> = pre_stats
    post_stats: Channel<QcStats> = post_stats
    umi_log: Channel<ProcessLog> = ch_umi_log
    adapterremoval_discarded_reads: Channel<DiscardedReads> = ch_adapterremoval_discarded_reads
    adapterremoval_logfile: Channel<LogFiles> = ch_adapterremoval_logfile
    adapterremoval_report: Channel<ReportFiles> = ch_adapterremoval_report
    complexity_filter: Channel<ComplexityFilterLogs> = ch_complexity_filter
    clumpify_log: Channel<ProcessLog> = ch_clumpify_log
    decontamination: Channel<DecontaminatedSample> = ch_decontamination
    hostile_reference: Channel<HostileReference> = ch_hostile_reference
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

record FastaSample {
    id: String
    fasta: Path
}

record HostileReference {
    reference_name: String
    reference_dir: Path
}

record ShortreadsPreprocessArgs {
    fastqc_args: String?
    seqfu_check_args: String?
    seqfu_stats_args: String?
    seqkit_stats_args: String?
    seqtk_comp_args: String?
    seqkit_sana_args: String?
    seqkit_pair_args: String?
    seqkit_seq_args: String?
    seqkit_replace_args: String?
    seqkit_rmdup_args: String?
    umitools_extract_args: String?
    trimmomatic_args: String?
    trimmomatic_args2: String?
    cutadapt_args: String?
    trimgalore_args: String?
    adapterremoval_bbduk_args: String?
    leehom_args: String?
    adapterremoval_fastp_args: String?
    adapterremoval_se_args: String?
    adapterremoval_pe_args: String?
    prinseqplusplus_args: String?
    complexity_bbduk_args: String?
    complexity_fastp_args: String?
    bbmap_clumpify_args: String?
    hostile_fetch_args: String?
    hostile_clean_args: String?
    deacon_index_args: String?
    deacon_filter_args: String?
}

record ProcessedReads {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record QcStats {
    id: String
    fastqc_html: Set<Path>?
    fastqc_zip: Set<Path>?
    seqfu_check: Path?
    seqfu_stats: Path?
    seqfu_multiqc: Path?
    seqkit_stats: Path?
    seqtk_stats: Path?
}

record ProcessLog {
    id: String
    log: Path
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

record ComplexityFilterLogs {
    id: String
    log: Path?
    report: Path?
}

record DecontaminatedSample {
    id: String
    fastq_filtered: Set<Path>
    json: Path?
    index: Path?
    index_id: String?
    summary: Path?
}
