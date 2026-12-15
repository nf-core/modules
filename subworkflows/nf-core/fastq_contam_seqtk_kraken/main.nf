// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// FASTQ_CONTAM_SEQTK_KRAKEN: Subsample FASTQs and perform contamination screening

nextflow.enable.types = true

include { KRAKEN2_KRAKEN2 as KRAKEN2 } from '../../../modules/nf-core/kraken2/kraken2/main'
include { SEQTK_SAMPLE               } from '../../../modules/nf-core/seqtk/sample/main'

workflow FASTQ_CONTAM_SEQTK_KRAKEN {
    take:
    ch_reads: Channel<ContamReads>
    sample_sizes: List<Float>
    kraken2_db: Value<Path>
    args: ContamArgs

    main:
    // Several sample sizes of one sample must not collide on ids or file names, so each task is keyed by
    // <id>_<n_reads> and the sample id and size are joined back on the emitted records
    ch_reads_with_n = ch_reads
        .combine(channel.fromList(sample_sizes))
        .map { r, n_reads ->
            record(id: "${r.id}_${n_reads}", sample_id: r.id, single_end: r.single_end, reads: r.reads, sample_size: n_reads)
        }
    ch_sizes = ch_reads_with_n.map { r -> record(id: r.id, sample_id: r.sample_id, sample_size: r.sample_size) }

    ch_subsampled = SEQTK_SAMPLE(
        ch_reads_with_n.map { r ->
            r + record(
                seqtk_sample_args: args.seqtk_sample_args,
            )
        }
    ).join(ch_sizes, by: 'id')

    ch_kraken = KRAKEN2(
        ch_subsampled.combine(db: kraken2_db).map { r ->
            r + args + record(
                single_end: r.reads.size() == 1,
                reads: r.reads.toSorted { f -> f.name },
                save_output_fastqs: false,
                save_reads_assignment: false,
            )
        }
    )

    emit:
    reports: Channel<KrakenReport> = ch_kraken.join(ch_sizes, by: 'id').map { r -> record(id: r.sample_id, sample_size: r.sample_size, report: r.report) }
    reads: Channel<SubsampledReads> = ch_subsampled.map { r -> record(id: r.sample_id, sample_size: r.sample_size, reads: r.reads) }
}

record ContamReads {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record ContamArgs {
    seqtk_sample_args: String?
    kraken2_kraken2_args: String?
    pigz_args: String?
}

record KrakenReport {
    id: String
    sample_size: Float
    report: Path
}

record SubsampledReads {
    id: String
    sample_size: Float
    reads: Set<Path>
}
