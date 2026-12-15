// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// FASTQ_ALIGN_DNA: Align fastq files to a reference genome

nextflow.enable.types = true

include { BOWTIE2_ALIGN                   } from '../../../modules/nf-core/bowtie2/align/main'
include { BWA_MEM as BWAMEM1_MEM          } from '../../../modules/nf-core/bwa/mem/main'
include { BWAMEM2_MEM                     } from '../../../modules/nf-core/bwamem2/mem/main'
include { BWAMEM3_MEM                     } from '../../../modules/nf-core/bwamem3/mem/main'
include { DRAGMAP_ALIGN                   } from '../../../modules/nf-core/dragmap/align/main'
include { SNAPALIGNER_ALIGN as SNAP_ALIGN } from '../../../modules/nf-core/snapaligner/align/main'
include { STROBEALIGN                     } from '../../../modules/nf-core/strobealign/main'

workflow FASTQ_ALIGN_DNA {
    take:
    reads: Channel<ReadsSample>
    aligner_index: Value<Path>
    fasta: Value<Path>
    aligner: String
    sort: Boolean
    args: AlignDnaArgs

    main:
    inputs = reads
        .combine(index: aligner_index)
        .combine(fasta: fasta)
        .map { r -> r + args + record(sort_bam: sort) }

    // Align fastq files to reference genome and (optionally) sort
    bam = channel.empty()
    if (aligner == 'bowtie2') {
        bowtie2 = BOWTIE2_ALIGN(
            inputs.map { r -> r + record(save_unaligned: false) }
        )

        bam = bowtie2.map { r -> record(id: r.id, bam: r.bam, index: null, report: r.log) }
    }
    else if (aligner == 'bwamem') {
        bwamem1 = BWAMEM1_MEM(inputs)
        bam = bwamem1.map { r -> record(id: r.id, bam: r.bam, index: r.csi, report: null) }
    }
    else if (aligner == 'bwamem2') {
        bwamem2 = BWAMEM2_MEM(inputs)
        bam = bwamem2.map { r -> record(id: r.id, bam: r.bam, index: null, report: null) }
    }
    else if (aligner == 'bwamem3') {
        bwamem3 = BWAMEM3_MEM(inputs)
        bam = bwamem3.map { r -> record(id: r.id, bam: r.aligned, index: r.index, report: null) }
    }
    else if (aligner == 'dragmap') {
        dragmap = DRAGMAP_ALIGN(
            inputs.map { r -> r + record(hashmap: r.index) }
        )

        bam = dragmap.map { r -> record(id: r.id, bam: r.bam, index: null, report: r.log) }
    }
    else if (aligner == 'snap') {
        snap = SNAP_ALIGN(inputs)
        // No bam index is emitted for snap
        bam = snap.map { r -> record(id: r.id, bam: r.bam, index: null, report: null) }
    }
    else if (aligner == 'strobealign') {
        strobealign = STROBEALIGN(inputs)
        bam = strobealign.map { r -> record(id: r.id, bam: r.bam, index: r.csi, report: null) }
    }
    else {
        error("Unknown aligner: ${aligner}")
    }

    emit:
    samples: Channel<AlignedDna> = bam.filter { r -> r.bam != null }
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record AlignDnaArgs {
    bowtie2_align_args: String?
    bwa_mem_args: String?
    bwamem2_mem_args: String?
    bwamem3_mem_args: String?
    dragmap_align_args: String?
    snapaligner_align_args: String?
    strobealign_args: String?
    samtools_args: String?
}

record AlignedDna {
    id: String
    bam: Path
    index: Path?
    report: Path?
}
