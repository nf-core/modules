// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Compare samples for identity with NGSCheckMate on BCFtools mpileup calls at SNP positions.
// Pass the options through `args`: '--no-version --ploidy 1 -c' (mpileup), '--no-version --output-type z --write-index=csi' (call) and '-V' (NGSCheckMate)

nextflow.enable.types = true

include { BCFTOOLS_MPILEUP } from '../../../modules/nf-core/bcftools/mpileup/main'
include { NGSCHECKMATE_NCM } from '../../../modules/nf-core/ngscheckmate/ncm/main'

workflow BAM_NGSCHECKMATE {
    take:
    ch_input: Channel<BamSample>
    snp_bed: Value<Path>
    fasta: Value<FastaFai>
    args: NgsCheckMateArgs

    main:
    ch_mpileup = BCFTOOLS_MPILEUP(
        ch_input
            .combine(intervals_mpileup: snp_bed)
            .combine(fasta)
            .map { r, ref -> r + ref + args + record(save_mpileup: false) }
    )

    ch_collected_vcfs = ch_mpileup
        .map { r -> r.vcf }
        .collect()
        .map { vcfs -> record(id: 'snp_bed', files: vcfs.toSorted { f -> f.name }) }

    ch_ncm = NGSCHECKMATE_NCM(
        ch_collected_vcfs
            .combine(snp_bed: snp_bed)
            .combine(fasta)
            .map { r, ref -> r + ref + args }
    )

    emit:
    ncm: Value<Ncm> = ch_ncm
    vcf: Channel<Vcf> = ch_mpileup.map { r -> record(id: r.id, vcf: r.vcf) }
}

record BamSample {
    id: String
    bam: Path
}

record FastaFai {
    fasta: Path
    fai: Path?
}

record NgsCheckMateArgs {
    bcftools_mpileup_args: String?
    bcftools_call_args: String?
    bcftools_view_args: String?
    ngscheckmate_ncm_args: String?
}

record Vcf {
    id: String
    vcf: Path
}

record Ncm {
    id: String
    corr_matrix: Path
    matched: Path
    all: Path
    pdf: Path?
}
