// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Apply base quality score recalibration per interval and merge the recalibrated files per sample

nextflow.enable.types = true

include { GATK4_APPLYBQSR } from '../../../modules/nf-core/gatk4/applybqsr/main'
include { SAMTOOLS_MERGE  } from '../../../modules/nf-core/samtools/merge/main'

workflow BAM_APPLYBQSR {
    take:
    input: Channel<RecalSample>
    references: Value<Reference>
    intervals: Channel<IntervalScatter>
    output_format: List<String>
    args: BamApplybqsrArgs

    main:
    input
        .map { r -> r.id }
        .collect()
        .subscribe { ids ->
            if (ids.size() != ids.toSet().size()) {
                error("BAM_APPLYBQSR: input channel 'input' has duplicate ids; ids must be unique.")
            }
        }

    reads_interval = input
        .combine(intervals)
        .map { r, iv ->
            def id = iv.intervals != null ? "${r.id}_${iv.intervals.name}" : r.id
            r + iv + record(id: id, sample_id: r.id)
        }

    // RUN APPLYBQSR
    applied = GATK4_APPLYBQSR(
        reads_interval.combine(references).map { r, ref ->
            r + ref + args + record(
                input: r.reads,
                input_index: r.index,
                bqsr_table: r.recal,
                output_format: output_format,
                output_prefix: r.num_intervals > 1 ? r.id : r.sample_id,
            )
        }
    )

    reads_applybqsr = applied.join(
        reads_interval.map { r -> record(id: r.id, sample_id: r.sample_id, num_intervals: r.num_intervals) },
        by: 'id',
        remainder: true,
    )

    reads_applybqsr.subscribe { r ->
        if (r.reads == null || r.num_intervals == null) {
            error("BAM_APPLYBQSR: recalibrated reads and scatter input have an unmatched element for id '${r.id}'.")
        }
    }

    reads_single = reads_applybqsr
        .filter { r -> r.num_intervals <= 1 }
        .map { r -> record(id: r.sample_id, reads: r.reads, index: r.index) }

    // For multiple intervals, gather and merge the recalibrated files
    reads_to_merge = reads_applybqsr
        .filter { r -> r.num_intervals > 1 }
        .map { r -> tuple(r.sample_id, r.num_intervals, record(reads: r.reads, index: r.index)) }
        .groupBy()
        .map { key, files ->
            def sorted = files.toSorted { f -> f.reads.name }
            record(id: key, reads: sorted.collect { f -> f.reads }, index: sorted.collect { f -> f.index })
        }

    merged = SAMTOOLS_MERGE(
        reads_to_merge
            .combine(references)
            .map { r, ref ->
                r + ref + args + record(
                    input_files: r.reads.toList(),
                    index_files: r.index.toList(),
                    index_format: output_format[1],
                )
            }
    )

    // Merged reads and index come from one module record, so no join is needed
    merged.subscribe { r ->
        if ((r.bam == null && r.cram == null) || r.index == null) {
            error("BAM_APPLYBQSR: merged reads and index have an unmatched element for id '${r.id}'.")
        }
    }

    emit:
    // Unified output: bam or cram depending on what was produced
    recal_out: Channel<RecalOut> = merged
        .map { r -> record(id: r.id, reads: r.bam ?: r.cram, index: r.index) }
        .mix(reads_single)
}

record RecalSample {
    id: String
    reads: Path
    index: Path
    recal: Path
}

record Reference {
    fasta: Path
    fai: Path
    dict: Path
}

record IntervalScatter {
    intervals: Path?
    num_intervals: Integer
}

record BamApplybqsrArgs {
    gatk4_applybqsr_args: String?
    samtools_args: String?
    samtools_merge_args: String?
}

record RecalOut {
    id: String
    reads: Path
    index: Path
}
