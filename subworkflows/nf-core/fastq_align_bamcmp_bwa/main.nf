// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Align reads to a primary and a contaminant genome with BWA, keep reads that map better to the primary one

nextflow.enable.types = true

include { BWA_MEM as BWA_MEM_PRIMARY                                    } from '../../../modules/nf-core/bwa/mem/main'
include { BWA_MEM as BWA_MEM_CONTAMINANT                                } from '../../../modules/nf-core/bwa/mem/main'
include { BAMCMP                                                        } from '../../../modules/nf-core/bamcmp/main'
include { BAM_SORT_STATS_SAMTOOLS as BAM_SORT_STATS_SAMTOOLS_UNFILTERED } from '../bam_sort_stats_samtools/main'
include { BAM_SORT_STATS_SAMTOOLS as BAM_SORT_STATS_SAMTOOLS_FILTERED   } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_BAMCMP_BWA {
    take:
    ch_reads: Channel<ReadsSample>
    primary_index: Value<Path>
    contaminant_index: Value<Path>
    fasta_fai: Value<FastaFai>
    args: BamcmpBwaArgs

    main:
    // Map reads with BWA to the primary index; output must be queryname sorted
    primary = BWA_MEM_PRIMARY(
        ch_reads
            .combine(index: primary_index)
            .combine(fasta: fasta_fai.map { ref -> ref.fasta })
            .map { r ->
                r + record(
                    sort_bam: true,
                    bwa_mem_args: args.bwa_mem_primary_args,
                    samtools_args: args.samtools_primary_args,
                    output_prefix: "${r.id}.primary",
                )
            }
    )

    // Map reads with BWA to the contaminant index; output must be queryname sorted
    contaminant = BWA_MEM_CONTAMINANT(
        ch_reads.combine(index: contaminant_index).map { r ->
            r + record(
                sort_bam: true,
                bwa_mem_args: args.bwa_mem_contaminant_args,
                samtools_args: args.samtools_contaminant_args,
                output_prefix: "${r.id}.contaminant",
            )
        }
    )

    primary_bam = primary
        .filter { r -> r.bam != null }
        .map { r -> record(id: r.id, bam: r.bam) }
    contaminant_bam = contaminant
        .filter { r -> r.bam != null }
        .map { r -> record(id: r.id, bam: r.bam) }

    // Use BAMCMP to retain only reads which map better to the primary genome.
    // It is highly recommended to use the "as" method, not the default "mapq" method as is included in the config.
    // This is because reads that align perfectly to multiple places in the contamination genome are given a MAPQ of 0,
    // so they would be retained if they map badly to the primary genome, but with MAPQ > 0.
    both_bams = primary_bam.join(contaminant_bam.map { r -> record(id: r.id, contaminant_bam: r.bam) }, by: 'id', remainder: true)

    both_bams.subscribe { r ->
        if (r.bam == null || r.contaminant_bam == null) {
            error("Sample ${r.id} has no matching primary and contaminant alignment")
        }
    }

    filtered = BAMCMP(
        both_bams.map { r ->
            r + args + record(
                primary_aligned_bam: r.bam,
                contaminant_aligned_bam: r.contaminant_bam,
            )
        }
    )

    unfiltered_sorted = BAM_SORT_STATS_SAMTOOLS_UNFILTERED(
        primary_bam.map { r -> record(id: r.id, bam: [r.bam], output_prefix: "${r.id}.unfiltered.sorted") },
        fasta_fai,
        record(samtools_sort_args: args.unfiltered_samtools_sort_args, samtools_index_args: args.unfiltered_samtools_index_args, samtools_stats_args: args.unfiltered_samtools_stats_args),
    )

    filtered_sorted = BAM_SORT_STATS_SAMTOOLS_FILTERED(
        filtered.map { r -> record(id: r.id, bam: [r.primary_filtered_bam], output_prefix: "${r.id}.filtered.sorted") },
        fasta_fai,
        record(samtools_sort_args: args.filtered_samtools_sort_args, samtools_index_args: args.filtered_samtools_index_args, samtools_stats_args: args.filtered_samtools_stats_args),
    )

    emit:
    samples: Channel<BamcmpAligned> = filtered_sorted
        .join(filtered.map { r -> record(id: r.id, contaminant_bam: r.contamination_bam) }, by: 'id')
        .join(
            unfiltered_sorted.map { r ->
                record(
                    id: r.id,
                    unfiltered_bam: r.bam,
                    unfiltered_index: r.index,
                    unfiltered_stats: r.stats,
                    unfiltered_flagstat: r.flagstat,
                    unfiltered_idxstats: r.idxstats,
                )
            },
            by: 'id'
        )
}

record ReadsSample {
    id: String
    reads: List<Path>
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record BamcmpBwaArgs {
    bwa_mem_primary_args: String?
    samtools_primary_args: String?
    bwa_mem_contaminant_args: String?
    samtools_contaminant_args: String?
    bamcmp_args: String?
    unfiltered_samtools_sort_args: String?
    unfiltered_samtools_index_args: String?
    unfiltered_samtools_stats_args: String?
    filtered_samtools_sort_args: String?
    filtered_samtools_index_args: String?
    filtered_samtools_stats_args: String?
}

record BamcmpAligned {
    id: String
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
    contaminant_bam: Path
    unfiltered_bam: Path
    unfiltered_index: Path
    unfiltered_stats: Path
    unfiltered_flagstat: Path
    unfiltered_idxstats: Path
}
