// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run SNPEFF to annotate VCF files

nextflow.enable.types = true

include { SNPEFF_SNPEFF     } from '../../../modules/nf-core/snpeff/snpeff/main'
include { HTSLIB_BGZIPTABIX } from '../../../modules/nf-core/htslib/bgziptabix/main'

workflow VCF_ANNOTATE_SNPEFF {
    take:
    ch_vcf: Channel<Vcf>
    snpeff_db: String
    snpeff_cache: Path?
    args: SnpeffArgs

    main:
    ch_snpeff = SNPEFF_SNPEFF(
        ch_vcf.map { r -> r + args + record(db: snpeff_db, cache: snpeff_cache) }
    )

    ch_bgziptabix = HTSLIB_BGZIPTABIX(
        ch_snpeff.map { r ->
            r + args + record(infile: r.vcf, action: 'compress', make_index: true, out_ext: 'vcf')
        }
    )

    emit:
    vcf_tbi: Channel<VcfTbi> = ch_bgziptabix
        .map { r -> record(id: r.id, vcf: r.output, tbi: r.index) }
        .join(ch_snpeff.map { r -> record(id: r.id, report: r.report, summary: r.summary_html, genes_txt: r.genes_txt) }, by: 'id')
}

record Vcf {
    id: String
    vcf: Path
}

record SnpeffArgs {
    snpeff_snpeff_args: String?
    htslib_bgziptabix_args: String?
    tabix_args: String?
}

record VcfTbi {
    id: String
    vcf: Path
    tbi: Path?
    report: Path
    summary: Path
    genes_txt: Path
}
