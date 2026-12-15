// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run SAMtools idxstats, then split reads in input bam into one bam per chromosome in idxstats output

nextflow.enable.types = true

include { SAMTOOLS_VIEW  } from '../../../modules/nf-core/samtools/view/main'
include { SAMTOOLS_INDEX } from '../../../modules/nf-core/samtools/index/main'

workflow BAM_SPLIT_BY_REGION {
    take:
    ch_bam: Channel<BamRegions>
    args: SplitArgs

    main:
    // One record per region named in the regions file, with the region in the id
    ch_bam_for_splitting = ch_bam.flatMap { r ->
        r.regions
            .splitCsv(header: ['seq_name', 'start', 'stop'], sep: '\t')
            .collect { stats ->
                def region = regionString(stats)
                record(id: "${r.id}_${region}", sample_id: r.id, genomic_region: region, bam: r.bam, bai: r.bai)
            }
    }

    // The region goes in the second argument string and the output prefix is <sample>_<region>
    split = SAMTOOLS_VIEW(
        ch_bam_for_splitting.map { r ->
            r + args + record(
                input: r.bam,
                index: r.bai,
                samtools_view_args2: r.genomic_region,
                output_prefix: r.id,
            )
        }
    )

    split_bam = split
        .filter { r -> r.bam != null }
        .map { r -> record(id: r.id, bam: r.bam) }

    // Index the output bams
    indexed = SAMTOOLS_INDEX(
        split_bam.map { r -> r + args + record(input: r.bam) }
    )

    emit:
    // Emit channel in the same format as was taken in by joining each bam with its bai.
    bam_bai: Channel<BamBaiRegion> = ch_bam_for_splitting
        .map { r -> record(id: r.id, sample_id: r.sample_id, genomic_region: r.genomic_region) }
        .join(split_bam, by: 'id')
        .join(indexed, by: 'id')
        .map { r ->
            record(id: r.id, sample_id: r.sample_id, genomic_region: r.genomic_region, bam: r.bam, bai: r.index)
        }
}

def regionString(stats: Map<String, String>) -> String {
    // If the regions file contains just a sequence name provide that
    if (!stats['start']) {
        return stats['seq_name']
    }

    // If a specific position is given, use that
    if (!stats['stop']) {
        return [stats['seq_name'], stats['start']].join(":")
    }

    // If a region between specific bps is requested use that
    return [[stats['seq_name'], stats['start']].join(":"), stats['stop']].join('-')
}

record BamRegions {
    id: String
    bam: Path
    bai: Path
    regions: Path
}

record SplitArgs {
    samtools_view_args: String?
    samtools_index_args: String?
}

record BamBaiRegion {
    id: String
    sample_id: String
    genomic_region: String
    bam: Path
    bai: Path
}
