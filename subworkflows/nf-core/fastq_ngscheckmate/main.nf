// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { NGSCHECKMATE_FASTQ  } from '../../../modules/nf-core/ngscheckmate/fastq/main'
include { NGSCHECKMATE_VAFNCM } from '../../../modules/nf-core/ngscheckmate/vafncm/main'

workflow FASTQ_NGSCHECKMATE {
    take:
    ch_fastq: Channel<Fastq>
    snp_pt: Value<Path>
    args: NgsCheckMateArgs

    main:
    ch_vaf = NGSCHECKMATE_FASTQ(
        ch_fastq.combine(snp_pt: snp_pt).map { r -> r + args }
    )

    ch_vafs = ch_vaf
        .map { r -> r.vaf }
        .collect()
        .map { vafs -> record(id: 'snp_pt', vafs: vafs.toSorted { f -> f.name }, ngscheckmate_vafncm_args: args.ngscheckmate_vafncm_args) }

    ch_ncm = NGSCHECKMATE_VAFNCM(ch_vafs)

    emit:
    vaf: Channel<Vaf> = ch_vaf
    ncm: Value<Ncm> = ch_ncm
}

record Fastq {
    id: String
    reads: List<Path>
}

record NgsCheckMateArgs {
    ngscheckmate_fastq_args: String?
    ngscheckmate_vafncm_args: String?
}

record Vaf {
    id: String
    vaf: Path
}

record Ncm {
    id: String
    corr_matrix: Path
    matched: Path
    all: Path
    pdf: Path?
}
