// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { UNTAR                                                         } from '../../../modules/nf-core/untar/main'
include { GUNZIP                                                        } from '../../../modules/nf-core/gunzip/main'
include { BISMARK_GENOMEPREPARATION as BISMARK_GENOMEPREPARATION_BOWTIE } from '../../../modules/nf-core/bismark/genomepreparation/main'
include { BISMARK_GENOMEPREPARATION as BISMARK_GENOMEPREPARATION_HISAT  } from '../../../modules/nf-core/bismark/genomepreparation/main'
include { BWAMETH_INDEX                                                 } from '../../../modules/nf-core/bwameth/index/main'
include { BWA_INDEX                                                     } from '../../../modules/nf-core/bwa/index/main'
include { BWAMEM3_INDEX                                                 } from '../../../modules/nf-core/bwamem3/index/main'
include { SAMTOOLS_FAIDX                                                } from '../../../modules/nf-core/samtools/faidx/main'

workflow FASTA_INDEX_METHYLSEQ {
    take:
    fasta: Channel<FastaIn>
    fasta_index: Channel<FaiIn>?
    bismark_index: Channel<IndexIn>?
    bwameth_index: Channel<IndexIn>?
    bwamem_index: Channel<IndexIn>?  // optional; bwa-mem3 `--meth` index when aligner is bwamem3
    aligner: String                  // bismark, bismark_hisat, bwameth, bwamem or bwamem3
    collecthsmetrics: Boolean        // whether to run picard collecthsmetrics
    use_mem2: Boolean                // generate mem2 index if no index provided, and bwameth is selected
    args: IndexArgs

    main:
    ch_fasta_index = channel.empty()

    // Check if fasta file is gzipped and decompress if needed
    gunzipped = GUNZIP(
        fasta
            .filter { r -> r.fasta.name.endsWith('.gz') }
            .map { r -> r + args + record(archive: r.fasta) }
    )

    ch_fasta = fasta
        .filter { r -> !r.fasta.name.endsWith('.gz') }
        .map { r -> record(id: r.id, fasta: r.fasta) }
        .mix(gunzipped.map { r -> record(id: r.id, fasta: r.gunzip) })

    // Use the supplied index of the selected aligner, untarred if needed, or generate one
    given_index = aligner == 'bwameth' ? bwameth_index : bwamem_index
    if (aligner.contains('bismark')) {
        given_index = bismark_index
    }

    // An unknown aligner gets no index
    if (!aligner.contains('bismark') && !(aligner in ['bwameth', 'bwamem', 'bwamem3'])) {
        ch_index = channel.empty()
    }
    else if (given_index) {
        untarred = UNTAR(
            given_index
                .filter { r -> r.index.name.endsWith('.gz') }
                .map { r -> r + args + record(archive: r.index) }
        )
        ch_index = given_index
            .filter { r -> !r.index.name.endsWith('.gz') }
            .mix(untarred.map { r -> record(id: r.id, index: r.untar) })
    }
    else if (aligner.contains('bismark')) {
        prep_input = ch_fasta.map { r ->
            def prep_args = aligner == 'bismark_hisat'
                ? args.bismark_genomepreparation_hisat_args
                : args.bismark_genomepreparation_bowtie_args
            r + record(bismark_genomepreparation_args: prep_args)
        }

        if (aligner == 'bismark_hisat') {
            ch_index = BISMARK_GENOMEPREPARATION_HISAT(prep_input)
        }
        else {
            ch_index = BISMARK_GENOMEPREPARATION_BOWTIE(prep_input)
        }
    }
    else if (aligner == 'bwameth') {
        ch_index = BWAMETH_INDEX(
            ch_fasta.map { r -> r + record(use_mem2: use_mem2) }
        )
    }
    else if (aligner == 'bwamem3') {
        // Set the BWAMEM3_INDEX args to '--meth' for a methylation index
        log.info("bwa-mem3 index not provided. Generating bwa-mem3 index from FASTA file.")

        ch_index = BWAMEM3_INDEX(
            ch_fasta.map { r -> r + args }
        )
    }
    else {
        log.info("BWA index not provided. Generating BWA index from FASTA file.")

        ch_index = BWA_INDEX(
            ch_fasta.map { r -> r + args }
        )
    }

    ch_bismark_index = aligner.contains('bismark') ? ch_index : channel.empty()
    ch_bwameth_index = aligner == 'bwameth' ? ch_index : channel.empty()
    ch_bwamem_index = aligner in ['bwamem', 'bwamem3'] ? ch_index : channel.empty()

    /*
     * Generate fasta index if not supplied for bwameth workflow or picard collecthsmetrics tool
     */
    if (aligner in ['bwameth', 'bwamem', 'bwamem3'] || collecthsmetrics) {
        // already existing fasta index
        if (fasta_index) {
            ch_fasta_index = fasta_index
        }
        else {
            log.info("Fasta index not provided. Generating fasta index from FASTA file.")
            ch_fasta_index = SAMTOOLS_FAIDX(
                ch_fasta.map { r -> r + args + record(get_sizes: false) }
            ).map { r -> record(id: r.id, fai: r.fai) }
        }
    }

    emit:
    fasta: Channel<FastaOut> = ch_fasta
    fasta_index: Channel<FaiIn> = ch_fasta_index
    bismark_index: Channel<IndexIn> = ch_bismark_index
    bwameth_index: Channel<IndexIn> = ch_bwameth_index
    bwamem_index: Channel<IndexIn> = ch_bwamem_index
}

record FastaIn {
    id: String
    fasta: Path
}

record FaiIn {
    id: String
    fai: Path
}

record IndexIn {
    id: String
    index: Path
}

record IndexArgs {
    gunzip_args: String?
    untar_args: String?
    untar_args2: String?
    bismark_genomepreparation_bowtie_args: String?
    bismark_genomepreparation_hisat_args: String?
    bwa_index_args: String?
    bwamem3_index_args: String?
    samtools_faidx_args: String?
}

record FastaOut {
    id: String
    fasta: Path
}
