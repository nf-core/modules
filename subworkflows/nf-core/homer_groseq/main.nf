// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

/*
 * Identify transcripts with homer
 */

nextflow.enable.types = true

include { UNZIP                  } from '../../../modules/nf-core/unzip/main'

include { HOMER_MAKETAGDIRECTORY } from '../../../modules/nf-core/homer/maketagdirectory/main'
include { HOMER_MAKEUCSCFILE     } from '../../../modules/nf-core/homer/makeucscfile/main'
include { HOMER_FINDPEAKS        } from '../../../modules/nf-core/homer/findpeaks/main'
include { HOMER_POS2BED          } from '../../../modules/nf-core/homer/pos2bed/main'

workflow HOMER_GROSEQ {
    take:
    bam: Channel<GroseqReads>
    fasta: Value<Path>
    uniqmap: Path?
    args: GroseqArgs

    main:
    if (!uniqmap) {
        ch_uniqmap = channel.value(null)
    }
    else if (uniqmap.name.endsWith('.zip')) {
        unzipped = UNZIP(
            args + record(id: '', archive: uniqmap)
        )
        ch_uniqmap = unzipped.map { r -> r.unzipped_archive }
    }
    else {
        ch_uniqmap = channel.value(uniqmap)
    }

    /*
     * Create a Tag Directory From The GRO-Seq experiment
     */
    tagdirs = HOMER_MAKETAGDIRECTORY(
        bam.combine(fasta: fasta).map { r -> r + args }
    )

    /*
     * Creating UCSC Visualization Files
     */
    ucsc = HOMER_MAKEUCSCFILE(
        tagdirs.map { r -> r + args + record(tagDir: r.tagdir) }
    )

    /*
     * Find transcripts directly from GRO-Seq
     */
    peaks = HOMER_FINDPEAKS(
        tagdirs.combine(uniqmap: ch_uniqmap).map { r -> r + args + record(tagDir: r.tagdir) }
    )

    /*
     * Convert peak file to bed file
     */
    beds = HOMER_POS2BED(
        peaks.map { r -> record(id: r.id, peaks: r.txt) }
    )

    emit:
    samples: Channel<GroseqResult> = tagdirs
        .join(ucsc.map { r -> record(id: r.id, bed_graph: r.bedGraph) }, by: 'id')
        .join(peaks.map { r -> record(id: r.id, peaks: r.txt) }, by: 'id')
        .join(beds, by: 'id')
}

record GroseqReads {
    id: String
    bam: List<Path>
}

record GroseqArgs {
    unzip_args: String?
    homer_maketagdirectory_args: String?
    homer_makeucscfile_args: String?
    homer_findpeaks_args: String?
}

record GroseqResult {
    id: String
    tagdir: Path
    bed_graph: Path
    peaks: Path
    bed: Path
}
