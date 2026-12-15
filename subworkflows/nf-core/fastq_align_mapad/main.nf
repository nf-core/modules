// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Alignment with mapAD and sort

nextflow.enable.types = true

include { MAPAD_MAP               } from '../../../modules/nf-core/mapad/map/main'
include { BAM_SORT_STATS_SAMTOOLS } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_MAPAD {
    take:
    ch_reads: Channel<ReadsSample>
    ch_index: Channel<MapadIndex>
    fasta_fai: Value<FastaFai>
    mismatch_parameter: Float
    double_stranded_library: Boolean
    five_prime_overhang: Float
    three_prime_overhang: Float
    deam_rate_double_stranded: Float
    deam_rate_single_stranded: Float
    indel_rate: Float
    args: MapadArgs

    main:
    // Each read/index combination gets a composite id (<sample>_<index>), so that one sample mapped
    // against several references keeps its outputs apart
    prepped = ch_reads
        .combine(ch_index)
        .map { r, i ->
            r + record(id: "${r.id}_${i.id}", sample_id: r.id, id_index: i.id, index: i.index)
        }

    mapad_params = record(
        mismatch_parameter: mismatch_parameter,
        double_stranded_library: double_stranded_library,
        five_prime_overhang: five_prime_overhang,
        three_prime_overhang: three_prime_overhang,
        deam_rate_double_stranded: deam_rate_double_stranded,
        deam_rate_single_stranded: deam_rate_single_stranded,
        indel_rate: indel_rate,
    )

    mapped = MAPAD_MAP(
        prepped.map { p -> p + args + mapad_params }
    )

    sorted = BAM_SORT_STATS_SAMTOOLS(
        mapped.map { r -> record(id: r.id, bam: [r.bam], output_prefix: "${r.id}.sorted") },
        fasta_fai,
        args,
    )

    emit:
    samples: Channel<MapadAligned> = sorted
        .join(mapped.map { r -> record(id: r.id, bam_unsorted: r.bam) }, by: 'id')
        .join(prepped.map { p -> record(id: p.id, sample_id: p.sample_id, id_index: p.id_index) }, by: 'id')
}

record ReadsSample {
    id: String
    reads: Path
}

record MapadIndex {
    id: String
    index: List<Path>
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record MapadArgs {
    mapad_map_args: String?
    samtools_sort_args: String?
    samtools_index_args: String?
    samtools_stats_args: String?
}

record MapadAligned {
    id: String
    sample_id: String
    id_index: String
    bam_unsorted: Path
    bam: Path
    index: Path
    stats: Path
    flagstat: Path
    idxstats: Path
}
