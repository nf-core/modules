// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { MAFFT_ALIGN as MAFFT_ALIGN_MODULE } from '../../../modules/nf-core/mafft/align/main'

workflow MAFFT_ALIGN {
    take:
    ch_fasta: Channel<MafftAlignSample>
    args: MafftAlignArgs

    main:

    ch_alignment = MAFFT_ALIGN_MODULE(
        ch_fasta.map { r -> r + args + record(compress: false) }
    )

    emit:
    alignment: Channel<MafftAlignResult> = ch_alignment
}

record MafftAlignSample {
    id: String
    fasta: Path
}

record MafftAlignArgs {
    mafft_align_args: String?
}

record MafftAlignResult {
    id: String
    fas: Path
}
