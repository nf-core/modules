// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run QC steps on BAM/CRAM files using Picard

nextflow.enable.types = true

include { PICARD_COLLECTMULTIPLEMETRICS } from '../../../modules/nf-core/picard/collectmultiplemetrics/main'
include { PICARD_COLLECTWGSMETRICS      } from '../../../modules/nf-core/picard/collectwgsmetrics/main'
include { PICARD_COLLECTHSMETRICS       } from '../../../modules/nf-core/picard/collecthsmetrics/main'

workflow BAM_QC_PICARD {
    take:
    ch_bam: Channel<BamSample>
    fasta: Value<Reference>
    args: PicardArgs

    main:
    ch_multiple = PICARD_COLLECTMULTIPLEMETRICS(
        ch_bam.combine(fasta).map { r, ref -> r + ref + args }
    )

    ch_hs = PICARD_COLLECTHSMETRICS(
        ch_bam
            .filter { r -> r.bait_intervals != null && r.target_intervals != null }
            .combine(fasta)
            .map { r, ref ->
                r + args + record(
                    ref: ref.fasta,
                    ref_fai: ref.fai,
                    ref_dict: ref.dict,
                    ref_gzi: ref.gzi,
                )
            }
    )

    ch_wgs = PICARD_COLLECTWGSMETRICS(
        ch_bam
            .filter { r -> r.bait_intervals == null || r.target_intervals == null }
            .combine(fasta)
            .map { r, ref -> r + ref + args }
    )

    ch_coverage = ch_hs
        .mix(ch_wgs)
        .map { r -> record(id: r.id, coverage_metrics: r.metrics) }

    emit:
    metrics: Channel<BamQc> = ch_multiple
        .join(ch_coverage, by: 'id')
        .map { r -> record(id: r.id, coverage_metrics: r.coverage_metrics, multiple_metrics: r.metrics) }
}

record BamSample {
    id: String
    bam: Path
    bai: Path
    bait_intervals: Path?
    target_intervals: Path?
}

record Reference {
    fasta: Path
    fai: Path
    dict: Path?
    gzi: Path?
}

record PicardArgs {
    picard_collectmultiplemetrics_args: String?
    picard_collecthsmetrics_args: String?
    picard_collectwgsmetrics_args: String?
}

record BamQc {
    id: String
    coverage_metrics: Path
    multiple_metrics: Set<Path>
}
