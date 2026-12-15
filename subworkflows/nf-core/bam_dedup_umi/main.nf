// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// BAM deduplication with UMI processing

nextflow.enable.types = true

include { BAM_DEDUP_STATS_SAMTOOLS_UMICOLLAPSE as BAM_DEDUP_STATS_SAMTOOLS_UMICOLLAPSE_TRANSCRIPTOME } from '../bam_dedup_stats_samtools_umicollapse/main'
include { BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS as BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS_TRANSCRIPTOME       } from '../bam_dedup_stats_samtools_umitools/main'
include { BAM_DEDUP_STATS_SAMTOOLS_UMICOLLAPSE as BAM_DEDUP_STATS_SAMTOOLS_UMICOLLAPSE_GENOME        } from '../bam_dedup_stats_samtools_umicollapse/main'
include { BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS as BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS_GENOME              } from '../bam_dedup_stats_samtools_umitools/main'
include { BAM_SORT_STATS_SAMTOOLS                                                                    } from '../bam_sort_stats_samtools/main'

include { UMITOOLS_PREPAREFORRSEM                                                                    } from '../../../modules/nf-core/umitools/prepareforrsem/main'
include { SAMTOOLS_SORT                                                                              } from '../../../modules/nf-core/samtools/sort/main'

workflow BAM_DEDUP_UMI {
    take:
    ch_genome_bam: Channel<GenomeBam>
    fasta_fai: Value<FastaFai>
    umi_dedup_tool: String                          // 'umicollapse' or 'umitools'
    umitools_dedup_stats: Boolean                   // whether to generate UMI-tools dedup stats
    ch_transcriptome_bam: Channel<TranscriptomeBam>
    transcript_fasta_fai: Value<FastaFai>
    umitools_dedup_primary_only: Boolean            // whether to filter to primary alignments before dedup
    args: BamDedupUmiArgs

    main:
    // Genome BAM deduplication
    if (umi_dedup_tool == "umicollapse") {
        genome = BAM_DEDUP_STATS_SAMTOOLS_UMICOLLAPSE_GENOME(ch_genome_bam, args).map { r ->
            umicollapseDedup(r)
        }
    }
    else if (umi_dedup_tool == "umitools") {
        genome = BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS_GENOME(
            ch_genome_bam,
            umitools_dedup_stats,
            umitools_dedup_primary_only,
            args,
        ).map { r -> umitoolsDedup(r) }
    }
    else {
        error("Unknown umi_dedup_tool '${umi_dedup_tool}'")
    }

    // Transcriptome BAM: coordinate sort, deduplicate, restore name sorting, then prepare for rsem or salmon

    sorted_transcriptome = BAM_SORT_STATS_SAMTOOLS(
        ch_transcriptome_bam.map { r -> record(id: r.id, bam: [r.bam], output_prefix: "${r.id}.transcriptome.sorted") },
        transcript_fasta_fai,
        record(samtools_sort_args: args.samtools_sort_transcriptome_args, samtools_index_args: args.samtools_index_args, samtools_stats_args: args.samtools_stats_args),
    )
    ch_single_end = ch_transcriptome_bam.map { r -> record(id: r.id, single_end: r.single_end) }

    if (umi_dedup_tool == "umicollapse") {
        transcriptome_dedup = BAM_DEDUP_STATS_SAMTOOLS_UMICOLLAPSE_TRANSCRIPTOME(
            sorted_transcriptome.map { r -> r + record(bai: r.index) },
            args,
        ).map { r -> umicollapseDedup(r) }
    }
    else {
        transcriptome_dedup = BAM_DEDUP_STATS_SAMTOOLS_UMITOOLS_TRANSCRIPTOME(
            sorted_transcriptome
                .join(ch_single_end, by: 'id')
                .map { r -> r + record(bai: r.index) },
            umitools_dedup_stats,
            umitools_dedup_primary_only,
            args,
        ).map { r -> umitoolsDedup(r) }
    }

    name_sorted = SAMTOOLS_SORT(
        transcriptome_dedup.combine(fasta_fai).map { r, ref ->
            r + ref + args + record(
                bam: [r.bam],
                index_format: '',
                output_prefix: "${r.id}.name_sorted",
            )
        }
    )

    // 4. Run prepare_for_rsem.py on paired-end BAM files
    // This fixes paired-end reads in name sorted BAM files
    // See: https://github.com/nf-core/rnaseq/issues/828
    ended_transcriptome = name_sorted.join(ch_single_end, by: 'id')

    prepared = UMITOOLS_PREPAREFORRSEM(
        ended_transcriptome
            .filter { r -> !r.single_end }
            .map { r -> r + args + record(output_prefix: "${r.id}_preparedforrsem") }
    )

    ch_dedup_transcriptome_bam = ended_transcriptome
        .filter { r -> r.single_end }
        .map { r -> record(id: r.id, bam: r.bam) }
        .mix(prepared)

    // Left joins on the name-sorted bam: single-end samples have no prepare_for_rsem output
    transcriptome_final = ch_dedup_transcriptome_bam
        .join(name_sorted.map { r -> record(id: r.id, sorted_bam: r.bam) }, by: 'id')
        .join(transcriptome_dedup.map { r -> record(id: r.id, dedup: r) }, by: 'id')
        .join(prepared.map { r -> record(id: r.id, filtered_bam: r.bam, prepare_for_rsem_log: r.log) }, by: 'id', remainder: true)

    emit:
    genome: Channel<GenomeDedup> = genome
    transcriptome: Channel<TranscriptomeDedup> = transcriptome_final.map { r ->
        record(
            id: r.id,
            bam: r.bam,
            dedup_bam: r.dedup.bam,
            sorted_bam: r.sorted_bam,
            sorted_bam_index: r.dedup.index,
            filtered_bam: r.filtered_bam,
            dedup_log: r.dedup.dedup_log,
            prepare_for_rsem_log: r.prepare_for_rsem_log,
            tsv_edit_distance: r.dedup.tsv_edit_distance,
            tsv_per_umi: r.dedup.tsv_per_umi,
            tsv_umi_per_position: r.dedup.tsv_umi_per_position,
            stats: r.dedup.stats,
            flagstat: r.dedup.flagstat,
            idxstats: r.dedup.idxstats,
        )
    }
}

def umicollapseDedup(r: UmicollapseDedupStats) -> GenomeDedup {
    return record(
        id: r.id,
        bam: r.bam,
        index: r.index,
        dedup_log: r.dedup_stats,
        tsv_edit_distance: null,
        tsv_per_umi: null,
        tsv_umi_per_position: null,
        stats: r.stats,
        flagstat: r.flagstat,
        idxstats: r.idxstats,
    )
}

def umitoolsDedup(r: UmitoolsDedupStats) -> GenomeDedup {
    return record(
        id: r.id,
        bam: r.bam,
        index: r.index,
        dedup_log: r.deduplog,
        tsv_edit_distance: r.tsv_edit_distance,
        tsv_per_umi: r.tsv_per_umi,
        tsv_umi_per_position: r.tsv_umi_per_position,
        stats: r.stats,
        flagstat: r.flagstat,
        idxstats: r.idxstats,
    )
}

record GenomeBam {
    id: String
    single_end: Boolean
    bam: Path
    bai: Path
}

record TranscriptomeBam {
    id: String
    single_end: Boolean
    bam: Path
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record BamDedupUmiArgs {
    umicollapse_args: String?
    umitools_dedup_args: String?
    samtools_view_primary_args: String?
    samtools_index_primary_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
    samtools_sort_transcriptome_args: String?
    samtools_sort_args: String?
    umitools_prepareforrsem_args: String?
}

record GenomeDedup {
    id: String
    bam: Path
    index: Path
    dedup_log: Path
    tsv_edit_distance: Path?
    tsv_per_umi: Path?
    tsv_umi_per_position: Path?
    stats: Path
    flagstat: Path
    idxstats: Path
}

record TranscriptomeDedup {
    id: String
    bam: Path
    dedup_bam: Path
    sorted_bam: Path?
    sorted_bam_index: Path
    filtered_bam: Path?
    dedup_log: Path
    prepare_for_rsem_log: Path?
    tsv_edit_distance: Path?
    tsv_per_umi: Path?
    tsv_umi_per_position: Path?
    stats: Path
    flagstat: Path
    idxstats: Path
}

record UmicollapseDedupStats {
    id: String
    bam: Path
    index: Path
    dedup_stats: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}

record UmitoolsDedupStats {
    id: String
    bam: Path
    index: Path
    deduplog: Path
    tsv_edit_distance: Path?
    tsv_per_umi: Path?
    tsv_umi_per_position: Path?
    stats: Path
    flagstat: Path
    idxstats: Path
}
