// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { WISECONDORX_CONVERT } from '../../../modules/nf-core/wisecondorx/convert/main'
include { WISECONDORX_PREDICT } from '../../../modules/nf-core/wisecondorx/predict/main'

workflow BAM_CNV_WISECONDORX {
    take:
    ch_bam: Channel<BamBai>
    fasta: Path?
    fai: Path?
    ref: Value<Path>
    blacklist: Path?
    args: WisecondorxArgs

    main:
    ch_npz = WISECONDORX_CONVERT(
        ch_bam.map { r -> r + args + record(fasta: fasta, fasta_fai: fai) }
    )

    ch_predict = WISECONDORX_PREDICT(
        ch_npz.combine(reference: ref).map { r -> r + args + record(blacklist: blacklist) }
    )

    emit:
    results: Channel<CnvResult> = ch_predict
}

record BamBai {
    id: String
    bam: Path
    bai: Path
}

record WisecondorxArgs {
    wisecondorx_convert_args: String?
    wisecondorx_predict_args: String?
}

record CnvResult {
    id: String
    aberrations_bed: Path?
    bins_bed: Path?
    segments_bed: Path?
    chr_statistics: Path?
    chr_plots: Set<Path>
    genome_plot: Path?
}
