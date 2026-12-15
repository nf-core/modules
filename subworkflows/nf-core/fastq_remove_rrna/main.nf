// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BOWTIE2_ALIGN                              } from '../../../modules/nf-core/bowtie2/align/main'
include { BOWTIE2_ALIGN as BOWTIE2_ALIGN_PE          } from '../../../modules/nf-core/bowtie2/align/main'
include { BOWTIE2_ALIGN as BOWTIE2_ALIGN_SECOND_PASS } from '../../../modules/nf-core/bowtie2/align/main'
include { BOWTIE2_BUILD                              } from '../../../modules/nf-core/bowtie2/build/main'
include { RIBODETECTOR                               } from '../../../modules/nf-core/ribodetector/main'
include { SAMTOOLS_FASTQ as SAMTOOLS_FASTQ_BOWTIE2   } from '../../../modules/nf-core/samtools/fastq/main'
include { SAMTOOLS_VIEW as SAMTOOLS_VIEW_BOWTIE2     } from '../../../modules/nf-core/samtools/view/main'
include { SEQKIT_REPLACE                             } from '../../../modules/nf-core/seqkit/replace/main'
include { SEQKIT_REPLACE as SEQKIT_REPLACE_U2T       } from '../../../modules/nf-core/seqkit/replace/main'
include { SEQKIT_STATS                               } from '../../../modules/nf-core/seqkit/stats/main'
include { SORTMERNA                                  } from '../../../modules/nf-core/sortmerna/main'
include { SORTMERNA as SORTMERNA_INDEX               } from '../../../modules/nf-core/sortmerna/main'

workflow FASTQ_REMOVE_RRNA {
    take:
    ch_reads: Channel<Reads>
    rrna_fastas: Value<Bag<Path>>
    sortmerna_index: Path?
    bowtie2_index: Path?
    ribo_removal_tool: String
    make_sortmerna_index: Boolean
    make_bowtie2_index: Boolean
    args: RemoveRrnaArgs

    main:

    ch_filtered_reads = ch_reads
    ch_sortmerna_log = channel.empty()
    ch_ribodetector_log = channel.empty()
    ch_seqkit_stats = channel.empty()
    ch_bowtie2_log = channel.empty()
    ch_bowtie2_log_second_pass = channel.empty()
    ch_bowtie2_index_out = channel.empty()
    ch_seqkit_prefixed = channel.empty()
    ch_seqkit_converted = channel.empty()

    if (ribo_removal_tool == 'sortmerna') {
        ch_sortmerna_index = channel.value(sortmerna_index)

        if (make_sortmerna_index) {
            ch_sortmerna_index = SORTMERNA_INDEX(
                rrna_fastas.map { fastas ->
                    record(id: 'rrna_refs', fastas: fastas.toSorted { f -> f.name }, sortmerna_args: args.sortmerna_index_args)
                }
            ).map { r -> r.index }
        }

        ch_sortmerna = SORTMERNA(
            ch_filtered_reads
                .combine(fastas: rrna_fastas)
                .combine(index: ch_sortmerna_index)
                .map { r -> r + args + record(fastas: r.fastas.toSorted { f -> f.name }) }
        )

        ch_filtered_reads = ch_sortmerna
            .join(ch_reads.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: r.reads.toSorted { f -> f.name }) }
        ch_sortmerna_log = ch_sortmerna.map { r -> record(id: r.id, log: r.log) }
    }
    else if (ribo_removal_tool == 'ribodetector') {
        // Run seqkit stats to determine average read length
        ch_seqkit_stats = SEQKIT_STATS(
            ch_filtered_reads.map { r -> r + args }
        )

        // Join stats with reads and calculate read length for RiboDetector
        ch_ribodetector = RIBODETECTOR(
            ch_filtered_reads
                .join(ch_seqkit_stats, by: 'id')
                .map { r ->
                    r + args + record(
                        fastq: r.reads,
                        length: getReadLengthFromSeqkitStats(r.stats),
                        output_prefix: "${r.id}.ribodetector",
                    )
                }
        )

        ch_filtered_reads = ch_ribodetector
            .join(ch_reads, by: 'id')
            .map { r -> record(id: r.id, single_end: r.single_end, reads: r.fastq.toSorted { f -> f.name }) }
        ch_ribodetector_log = ch_ribodetector.map { r -> record(id: r.id, log: r.log) }
    }
    else if (ribo_removal_tool in ['bowtie2', 'bowtie2_two_pass']) {
        ch_bowtie2_index = channel.value(bowtie2_index)

        if (make_bowtie2_index) {
            // Process each rRNA file to add unique prefixes and convert U to T
            // This prevents duplicate sequence IDs in SAM header when combining databases

            // Step 1: Add filename prefixes to sequence headers
            ch_seqkit_prefixed = SEQKIT_REPLACE(
                rrna_fastas.flatMap { fastas -> fastas }.map { fasta_file ->
                    record(id: fasta_file.baseName, fastx: fasta_file, out_ext: '', seqkit_replace_args: args.seqkit_replace_args, output_prefix: "${fasta_file.baseName}_prefixed")
                }
            )

            // Step 2: Convert U to T in sequences (RNA to DNA)
            ch_seqkit_converted = SEQKIT_REPLACE_U2T(
                ch_seqkit_prefixed.map { r ->
                    record(id: "${r.id}_dna", fastx: r.fastx, out_ext: '', seqkit_replace_args: args.seqkit_replace_u2t_args, output_prefix: "${r.id}_dna_converted")
                }
            )

            // Collect processed files (already prefixed and U->T converted)
            ch_combined_fasta = COMBINE_RRNA_FASTAS(
                ch_seqkit_converted.collect().map { rs ->
                    record(id: 'rrna_refs', fastas: rs.collect { r -> r.fastx }.toSorted { f -> f.name })
                }
            )

            ch_bowtie2_build = BOWTIE2_BUILD(
                ch_combined_fasta.map { r -> r + args }
            )

            ch_bowtie2_index = ch_bowtie2_build.map { r -> r.index }
            ch_bowtie2_index_out = ch_bowtie2_build.flatMap { r -> [r] }
        }

        // Branch reads by single-end vs paired-end for different filtering strategies
        ch_reads_single_end = ch_filtered_reads.filter { r -> r.single_end }
        ch_reads_paired_end = ch_filtered_reads.filter { r -> !r.single_end }

        // Single-end: bowtie2's --un-gz writes the unaligned reads directly
        ch_bowtie2_se = BOWTIE2_ALIGN(
            ch_reads_single_end.combine(index: ch_bowtie2_index).map { r ->
                r + args + record(
                    save_unaligned: true,
                    sort_bam: false,
                    output_prefix: "${r.id}.bowtie2_rrna",
                )
            }
        )

        ch_bowtie2_reads_se = ch_bowtie2_se.map { r ->
            record(id: r.id, single_end: true, reads: r.fastq.toSorted { f -> f.name })
        }

        // Single-end only: a second pass on the first pass's unaligned reads
        if (ribo_removal_tool == 'bowtie2_two_pass') {
            ch_bowtie2_second = BOWTIE2_ALIGN_SECOND_PASS(
                ch_bowtie2_reads_se.combine(index: ch_bowtie2_index).map { r ->
                    r + record(
                        save_unaligned: true,
                        sort_bam: false,
                        bowtie2_align_args: args.bowtie2_align_second_pass_args,
                        output_prefix: "${r.id}.bowtie2_rrna_pass2",
                    )
                }
            )

            ch_bowtie2_log_second_pass = ch_bowtie2_second.map { r -> record(id: r.id, log: r.log) }

            // A single-end sample missing from either pass's FASTQ output stops the run
            ch_bowtie2_reads_se = ch_reads_single_end
                .join(ch_bowtie2_second.map { r -> record(id: r.id, second_fastq: r.fastq) }, by: 'id', remainder: true)
                .map { r ->
                    if (r.second_fastq == null || r.second_fastq.isEmpty()) {
                        error("No Bowtie2 second-pass FASTQ for '${r.id}': the two passes need different output names; rerun without -resume, since the first pass's FASTQ may have been overwritten")
                    }
                    record(id: r.id, single_end: true, reads: r.second_fastq.toSorted { f -> f.name })
                }
        }

        // For paired-end reads: bowtie2's --un-conc-gz outputs pairs that didn't
        // align concordantly, which INCLUDES pairs where one mate aligned.
        // We need to filter via samtools to get pairs where BOTH mates are unmapped.
        ch_bowtie2_pe = BOWTIE2_ALIGN_PE(
            ch_reads_paired_end.combine(index: ch_bowtie2_index).map { r ->
                r + record(
                    save_unaligned: false,
                    sort_bam: false,
                    bowtie2_align_args: args.bowtie2_align_pe_args,
                    output_prefix: "${r.id}.bowtie2_rrna",
                )
            }
        )

        ch_bowtie2_log = ch_bowtie2_se
            .mix(ch_bowtie2_pe)
            .map { r -> record(id: r.id, log: r.log) }

        // Filter BAM for read pairs where BOTH mates are unmapped (flag 12 = 4 + 8)
        // This removes any pair where at least one mate aligned to rRNA
        ch_view = SAMTOOLS_VIEW_BOWTIE2(
            ch_bowtie2_pe.map { r ->
                r + args + record(input: r.bam, output_prefix: "${r.id}.bowtie2_unmapped")
            }
        )

        // Convert filtered BAM back to paired FASTQ
        ch_fastq = SAMTOOLS_FASTQ_BOWTIE2(
            ch_view.map { r ->
                r + args + record(
                    single_end: false,
                    input: r.bam,
                    interleave: false,
                    output_prefix: "${r.id}.bowtie2_filtered",
                )
            }
        )

        // Combine single-end and paired-end results
        ch_filtered_reads = ch_bowtie2_reads_se.mix(
            ch_fastq.map { r ->
                record(id: r.id, single_end: false, reads: r.fastq.toSorted { f -> f.name })
            }
        )
    }
    else {
        error("ribo_removal_tool must be 'sortmerna', 'ribodetector', 'bowtie2' or 'bowtie2_two_pass', got '${ribo_removal_tool}'")
    }

    emit:
    // Per-tool logs exist only for the tool that ran, so they stay separate emits
    reads: Channel<Reads> = ch_filtered_reads
    sortmerna_log: Channel<LogFile> = ch_sortmerna_log
    ribodetector_log: Channel<LogFile> = ch_ribodetector_log
    seqkit_stats: Channel<StatsFile> = ch_seqkit_stats
    bowtie2_log: Channel<LogFile> = ch_bowtie2_log
    bowtie2_log_second_pass: Channel<LogFile> = ch_bowtie2_log_second_pass
    bowtie2_index: Channel<BowtieIndex> = ch_bowtie2_index_out
    seqkit_prefixed: Channel<FastaFile> = ch_seqkit_prefixed
    seqkit_converted: Channel<FastaFile> = ch_seqkit_converted
}

process COMBINE_RRNA_FASTAS {
    input:
    record(
        id: String,
        fastas: List<Path>
    )

    output:
    record(
        id: id,
        fasta: file('rrna_combined_dna.fasta'),
    )

    script:
    """
    cat ${fastas.join(' ')} > rrna_combined_dna.fasta
    """

    stub:
    """
    touch rrna_combined_dna.fasta
    """
}

// Function that parses seqkit stats TSV output to extract the mean read length
// for use with RiboDetector's -l parameter
def getReadLengthFromSeqkitStats(stats_file: Path) -> Integer {
    def lines = stats_file.text.readLines()
    if (lines.size() < 2) {
        return 100 // Default fallback
    }

    def header = lines[0].tokenize('\t')
    def avgLenIdx = header.indexOf('avg_len')
    if (avgLenIdx < 0) {
        return 100 // Default fallback if column not found
    }

    // Calculate mean avg_len across all files in the stats output
    def avgLens = (1..<lines.size()).collect { i -> lines[i].tokenize('\t')[avgLenIdx].toFloat() }
    def meanAvgLen = avgLens.sum() / avgLens.size()

    return Math.round(meanAvgLen)
}

record Reads {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record RemoveRrnaArgs {
    sortmerna_args: String?
    sortmerna_index_args: String?
    ribodetector_args: String?
    seqkit_stats_args: String?
    bowtie2_align_args: String?
    bowtie2_align_pe_args: String?
    bowtie2_align_second_pass_args: String?
    bowtie2_build_args: String?
    samtools_view_args: String?
    samtools_fastq_args: String?
    seqkit_replace_args: String?
    seqkit_replace_u2t_args: String?
}

record LogFile {
    id: String
    log: Path
}

record StatsFile {
    id: String
    stats: Path
}

record FastaFile {
    id: String
    fastx: Path
}

record BowtieIndex {
    id: String
    index: Path
}
