// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BCFTOOLS_VIEW        } from '../../../modules/nf-core/bcftools/view/main'
include { ENSEMBLVEP_FILTERVEP } from '../../../modules/nf-core/ensemblvep/filtervep/main'
include { HTSLIB_BGZIPTABIX    } from '../../../modules/nf-core/htslib/bgziptabix/main'

workflow VCF_FILTER_BCFTOOLS_ENSEMBLVEP {
    take:
    ch_vcf: Channel<VcfSample>
    filter_vep_feature_file: Value<Path?>
    filter_with_bcftools: Boolean
    filter_with_filter_vep: Boolean
    args: VcfFilterArgs

    main:
    ch_after_view = ch_vcf.map { r -> record(id: r.id, vcf: r.vcf, index: r.index) }

    // Since bcftools is likely much faster than filter_vep,
    // we run it first to reduce the number of variants that filter_vep has to process.
    if (filter_with_bcftools) {
        ch_after_view = BCFTOOLS_VIEW(
            ch_after_view.map { r -> r + args + record(output_prefix: "${r.id}_filtered") }
        )
    }

    ch_output = ch_after_view

    if (filter_with_filter_vep) {
        ch_filtered = ENSEMBLVEP_FILTERVEP(
            ch_after_view
                .combine(feature_file: filter_vep_feature_file)
                .map { r ->
                    r + args + record(
                        input: r.vcf,
                        extension: 'vcf',
                        output_prefix: "${r.id}_filtered",
                    )
                }
        )

        ch_output = HTSLIB_BGZIPTABIX(
            ch_filtered.map { r ->
                r + args + record(
                    infile: r.output,
                    action: 'compress',
                    make_index: true,
                    out_ext: 'vcf',
                )
            }
        ).map { r -> record(id: r.id, vcf: r.output, index: r.index) }
    }

    emit:
    vcf: Channel<FilteredVcf> = ch_output
}

record VcfSample {
    id: String
    vcf: Path
    index: Path?
}

record VcfFilterArgs {
    bcftools_view_args: String?
    ensemblvep_filtervep_args: String?
    htslib_bgziptabix_args: String?
    tabix_args: String?
}

record FilteredVcf {
    id: String
    vcf: Path
    index: Path?
}
