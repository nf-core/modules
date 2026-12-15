// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Extract per-base methylation and plot methylation bias with MethylDackel

nextflow.enable.types = true

include { METHYLDACKEL_EXTRACT } from '../../../modules/nf-core/methyldackel/extract/main'
include { METHYLDACKEL_MBIAS   } from '../../../modules/nf-core/methyldackel/mbias/main'

workflow BAM_METHYLDACKEL {
    take:
    ch_bam: Channel<BamBai>
    fasta: Value<FastaFai>
    args: MethyldackelArgs

    main:
    ch_extract = METHYLDACKEL_EXTRACT(
        ch_bam.combine(fasta).map { r, ref -> r + ref + args }
    )

    ch_mbias = METHYLDACKEL_MBIAS(
        ch_bam.combine(fasta).map { r, ref -> r + ref + args }
    )

    emit:
    methylation: Channel<Methylation> = ch_extract
        .join(ch_mbias.map { r -> record(id: r.id, mbias: r.txt) }, by: 'id')
}

record BamBai {
    id: String
    bam: Path
    bai: Path
}

record FastaFai {
    fasta: Path
    fai: Path
}

record MethyldackelArgs {
    methyldackel_extract_args: String?
    methyldackel_mbias_args: String?
}

record Methylation {
    id: String
    bedgraph: Path?
    methylkit: Path?
    mbias: Path
}
