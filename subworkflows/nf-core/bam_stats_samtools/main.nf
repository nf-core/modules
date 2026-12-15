// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run SAMtools stats, flagstat and idxstats

nextflow.enable.types = true

include { SAMTOOLS_STATS    } from '../../../modules/nf-core/samtools/stats/main'
include { SAMTOOLS_IDXSTATS } from '../../../modules/nf-core/samtools/idxstats/main'
include { SAMTOOLS_FLAGSTAT } from '../../../modules/nf-core/samtools/flagstat/main'

workflow BAM_STATS_SAMTOOLS {
    take:
    ch_bam_bai: Channel<BamBai>
    fasta_fai: Value<FastaFai>
    args: BamStatsArgs

    main:
    ch_stats = SAMTOOLS_STATS(
        ch_bam_bai
            .combine(fasta_fai)
            .map { r, ref -> r + ref + args + record(input: r.bam, input_index: r.bai) }
    )

    ch_flagstat = SAMTOOLS_FLAGSTAT(ch_bam_bai)

    ch_idxstats = SAMTOOLS_IDXSTATS(ch_bam_bai)

    emit:
    samples: Channel<BamStats> = ch_stats
        .join(ch_flagstat, by: 'id')
        .join(ch_idxstats, by: 'id')
}

record BamBai {
    id: String
    bam: Path
    bai: Path
    output_prefix: String?
}

record BamStatsArgs {
    samtools_stats_args: String?
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record BamStats {
    id: String
    stats: Path
    flagstat: Path
    idxstats: Path
}
