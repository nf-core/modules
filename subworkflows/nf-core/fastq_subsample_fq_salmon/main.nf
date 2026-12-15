// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Sub-sample FastQ files and pseudo-align with Salmon
//      can be used to infer strandedness of library

nextflow.enable.types = true

include { SALMON_INDEX } from '../../../modules/nf-core/salmon/index/main'
include { FQ_SUBSAMPLE } from '../../../modules/nf-core/fq/subsample/main'
include { SALMON_QUANT } from '../../../modules/nf-core/salmon/quant/main'

workflow FASTQ_SUBSAMPLE_FQ_SALMON {
    take:
    ch_reads: Channel<ReadsSample>
    genome_fasta: Path?         // optional decoy genome for the index
    transcript_fasta: Path
    gtf: Path
    index: Path?                // required when make_index is false
    make_index: Boolean            // whether to create salmon index before running salmon quant
    args: SubsampleSalmonArgs

    main:
    // Create Salmon index if required
    if (make_index) {
        ch_salmon_index = SALMON_INDEX(
            args + record(
                id: 'salmon_index',
                transcript_fasta: transcript_fasta,
                genome_fasta: genome_fasta,
            )
        ).map { r -> r.index }
    }
    else if (index != null) {
        ch_salmon_index = channel.value(index)
    }
    else {
        error('A salmon index is required when make_index is false')
    }

    // Sub-sample FastQ files with fq
    ch_subsampled = FQ_SUBSAMPLE(
        ch_reads.map { r -> r + args + record(fastq: r.reads) }
    )

    // Pseudo-alignment with Salmon
    ch_quant = SALMON_QUANT(
        ch_subsampled
            .join(ch_reads, by: 'id')
            .combine(index: ch_salmon_index)
            .map { r ->
                r + args + record(
                    reads: r.fastq.toSorted { f -> f.name },
                    gtf: gtf,
                    transcript_fasta: transcript_fasta,
                )
            }
    )

    emit:
    index: Value<Path> = ch_salmon_index
    quant: Channel<SubsampledQuant> = ch_quant.join(
        ch_subsampled.map { r -> record(id: r.id, reads: r.fastq.toSorted { f -> f.name }) },
        by: 'id'
    )
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record SubsampleSalmonArgs {
    salmon_index_args: String?
    fq_subsample_args: String?
    salmon_quant_args: String?
}

record SubsampledQuant {
    id: String
    reads: List<Path>
    results: Path
    json_info: Path?
    lib_format_counts: Path?
}
