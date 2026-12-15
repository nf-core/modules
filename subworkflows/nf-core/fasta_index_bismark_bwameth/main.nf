// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { UNTAR                     } from '../../../modules/nf-core/untar/main'
include { GUNZIP                    } from '../../../modules/nf-core/gunzip/main'
include { BISMARK_GENOMEPREPARATION } from '../../../modules/nf-core/bismark/genomepreparation/main'
include { BWAMETH_INDEX             } from '../../../modules/nf-core/bwameth/index/main'
include { SAMTOOLS_FAIDX            } from '../../../modules/nf-core/samtools/faidx/main'

workflow FASTA_INDEX_BISMARK_BWAMETH {
    take:
    fasta_fai: Channel<FastaIn>
    bismark_index: Path?
    bwameth_index: Path?
    aligner: String
    use_mem2: Boolean
    args: IndexArgs

    main:
    bismark = channel.empty()
    bwameth = channel.empty()

    // Check if fasta file is gzipped and decompress if needed
    gunzipped = GUNZIP(
        fasta_fai
            .filter { r -> r.fasta.name.endsWith('.gz') }
            .map { r -> r + args + record(archive: r.fasta) }
    )

    fasta = fasta_fai
        .filter { r -> !r.fasta.name.endsWith('.gz') }
        .map { r -> record(id: r.id, fasta: r.fasta) }
        .mix(gunzipped.map { r -> record(id: r.id, fasta: r.gunzip) })

    faidx = SAMTOOLS_FAIDX(
        fasta.map { r -> r + args + record(get_sizes: false) }
    )

    fasta_with_fai = fasta.join(faidx, by: 'id')

    // Aligner: bismark or bismark_hisat
    if (aligner.contains('bismark')) {
        /*
         * Generate bismark index if not supplied
         */
        if (bismark_index != null) {
            // The supplied index is unpacked when it is an archive
            if (bismark_index.name.endsWith('.gz')) {
                untar_input = channel.of(args + record(id: 'bismark_index', archive: bismark_index))
                bismark = UNTAR(untar_input).map { r -> record(id: r.id, index: r.untar) }
            }
            else {
                bismark = channel.of(record(id: 'bismark_index', index: bismark_index))
            }
        }
        else {
            bismark = BISMARK_GENOMEPREPARATION(
                fasta_with_fai.map { r -> r + args }
            )
        }
    }
    else if (aligner == 'bwameth') {
        /*
         * Generate bwameth index if not supplied
         */
        if (bwameth_index != null) {
            // The supplied index is unpacked when it is an archive
            if (bwameth_index.name.endsWith('.gz')) {
                untar_input = channel.of(args + record(id: 'bwameth_index', archive: bwameth_index))
                bwameth = UNTAR(untar_input).map { r -> record(id: r.id, index: r.untar) }
            }
            else {
                bwameth = channel.of(record(id: 'bwameth_index', index: bwameth_index))
            }
        }
        else {
            bwameth = BWAMETH_INDEX(
                fasta_with_fai.map { r -> r + record(use_mem2: use_mem2) }
            )
        }
    }

    emit:
    fasta_fai: Channel<FastaFaiOut> = fasta_with_fai
    bismark_index: Channel<IndexOut> = bismark
    bwameth_index: Channel<IndexOut> = bwameth
}

record FastaIn {
    id: String
    fasta: Path
}

record IndexArgs {
    gunzip_args: String?
    samtools_faidx_args: String?
    bismark_genomepreparation_args: String?
    untar_args: String?
    untar_args2: String?
}

record FastaFaiOut {
    id: String
    fasta: Path
    fai: Path
}

record IndexOut {
    id: String
    index: Path
}
