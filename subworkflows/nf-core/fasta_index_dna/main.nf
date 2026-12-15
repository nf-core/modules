// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// FASTA_INDEX_DNA: Build aligner specific index for fasta files

nextflow.enable.types = true

include { BOWTIE2_BUILD                   } from '../../../modules/nf-core/bowtie2/build/main'
include { BWA_INDEX as BWAMEM1_INDEX      } from '../../../modules/nf-core/bwa/index/main'
include { BWAMEM2_INDEX                   } from '../../../modules/nf-core/bwamem2/index/main'
include { BWAMEM3_INDEX                   } from '../../../modules/nf-core/bwamem3/index/main'
include { DRAGMAP_HASHTABLE               } from '../../../modules/nf-core/dragmap/hashtable/main'
include { SNAPALIGNER_INDEX as SNAP_INDEX } from '../../../modules/nf-core/snapaligner/index/main'

workflow FASTA_INDEX_DNA {
    take:
    ch_fasta: Channel<FastaIn>
    altliftover: Value<Path?>  // only used if aligner is snap
    aligner: String        // aligner [bowtie2, bwamem, bwamem2, bwamem3, dragmap, snap]
    args: IndexArgs

    main:
    if (aligner != "snap") {
        altliftover.subscribe { liftover ->
            if (liftover != null) {
                error("Liftover file is only currently supported for aligner `snap`")
            }
        }
    }

    ch_index_input = ch_fasta.map { r -> r + args }

    // Handle different aligners using conditional logic
    if (aligner == 'bowtie2') {
        ch_aligner_index = BOWTIE2_BUILD(ch_index_input)
    }
    else if (aligner == 'bwamem') {
        ch_aligner_index = BWAMEM1_INDEX(ch_index_input)
    }
    else if (aligner == 'bwamem2') {
        ch_aligner_index = BWAMEM2_INDEX(ch_index_input)
    }
    else if (aligner == 'bwamem3') {
        ch_aligner_index = BWAMEM3_INDEX(ch_index_input)
    }
    else if (aligner == 'dragmap') {
        ch_aligner_index = DRAGMAP_HASHTABLE(ch_index_input).map { r ->
            record(id: r.id, index: r.hashmap)
        }
    }
    else if (aligner == 'snap') {
        ch_aligner_index = SNAP_INDEX(
            ch_index_input.combine(altliftoverfile: altliftover)
        )
    }
    else {
        error("Unknown aligner: ${aligner}")
    }

    emit:
    index: Channel<AlignerIndex> = ch_aligner_index
}

record FastaIn {
    id: String
    fasta: Path
}

record IndexArgs {
    bowtie2_build_args: String?
    bwa_index_args: String?
    bwamem2_index_args: String?
    bwamem3_index_args: String?
    dragmap_hashtable_args: String?
    snapaligner_index_args: String?
}

record AlignerIndex {
    id: String
    index: Path
}
