// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Alignment with bwa aln and sort

nextflow.enable.types = true

include { BWA_ALN        } from '../../../modules/nf-core/bwa/aln/main'
include { BWA_SAMSE      } from '../../../modules/nf-core/bwa/samse/main'
include { BWA_SAMPE      } from '../../../modules/nf-core/bwa/sampe/main'
include { SAMTOOLS_INDEX } from '../../../modules/nf-core/samtools/index/main'

workflow FASTQ_ALIGN_BWAALN {
    take:
    reads: Channel<ReadsSample>
    index: Channel<AlnIndex>
    args: BwaAlnArgs

    main:
    // Each read/index combination gets a composite id (<sample>_<index>), so that one sample mapped
    // against several references keeps its outputs apart
    prepped = reads
        .combine(index)
        .map { r, i ->
            r + record(id: "${r.id}_${i.id}", sample_id: r.id, id_index: i.id, index: i.index)
        }

    sai = BWA_ALN(
        prepped.map { p -> p + args }
    )

    sai_for_bam = prepped.join(sai.map { s -> record(id: s.id, sai: s.sai.toSorted { f -> f.name }) }, by: 'id')

    // Split as PE/SE have different SAI -> BAM commands
    pe = BWA_SAMPE(
        sai_for_bam
            .filter { p -> !p.single_end }
            .map { p -> p + args }
    )

    se = BWA_SAMSE(
        sai_for_bam
            .filter { p -> p.single_end }
            .map { p -> p + args + record(reads: p.reads[0], sai: p.sai[0]) }
    )

    bam = pe.mix(se)

    indexed = SAMTOOLS_INDEX(
        bam.map { r -> r + args + record(input: r.bam) }
    )

    emit:
    samples: Channel<AlignedBwaAln> = bam
        .join(indexed, by: 'id')
        .join(prepped.map { p -> record(id: p.id, sample_id: p.sample_id, id_index: p.id_index) }, by: 'id')
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record AlnIndex {
    id: String
    index: Path
}

record BwaAlnArgs {
    bwa_aln_args: String?
    bwa_samse_args: String?
    bwa_sampe_args: String?
    samtools_index_args: String?
}

record AlignedBwaAln {
    id: String
    sample_id: String
    id_index: String
    bam: Path
    index: Path
}
