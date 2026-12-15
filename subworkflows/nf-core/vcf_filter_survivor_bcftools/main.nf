// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Filter a structural variant VCF with SURVIVOR and/or bcftools

nextflow.enable.types = true

include { BCFTOOLS_FILTER                                   } from '../../../modules/nf-core/bcftools/filter/main'
include { HTSLIB_BGZIPTABIX as HTSLIB_BGZIPTABIX_DECOMPRESS } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { HTSLIB_BGZIPTABIX as HTSLIB_BGZIPTABIX_COMPRESS   } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { SURVIVOR_FILTER                                   } from '../../../modules/nf-core/survivor/filter/main'

workflow VCF_FILTER_SURVIVOR_BCFTOOLS {
    take:
    ch_vcf: Channel<VcfSample>
    minsv: Integer
    maxsv: Integer
    minallelefreq: Float
    minnumreads: Integer
    tools_to_use: List<String>
    args: FilterArgs

    main:
    ch_vcf
        .map { r -> r.id }
        .collect()
        .subscribe { ids ->
            if (ids.size() != ids.toSet().size()) {
                error("VCF_FILTER_SURVIVOR_BCFTOOLS: input channel 'ch_vcf' has duplicate ids; ids must be unique.")
            }
        }

    def allowed_tools = ['survivor', 'bcftools']
    if (tools_to_use.isEmpty() || !tools_to_use.every { tool -> tool in allowed_tools }) {
        error("VCF_FILTER_SURVIVOR_BCFTOOLS: `tools_to_use` must be a list of one or more of ${allowed_tools.join(', ')}, got: ${tools_to_use}")
    }

    ch_filtered_vcf = ch_vcf.map { r -> record(id: r.id, vcf: r.vcf) }

    // SURVIVOR can only read uncompressed VCFs
    if ('survivor' in tools_to_use) {
        ch_decompressed = HTSLIB_BGZIPTABIX_DECOMPRESS(
            ch_vcf.map { r ->
                r + record(
                    infile: r.vcf,
                    action: 'decompress',
                    make_index: false,
                    out_ext: 'vcf',
                    htslib_bgziptabix_args: args.htslib_bgziptabix_decompress_args,
                )
            }
        )

        ch_decompressed_bed = ch_decompressed.join(ch_vcf, by: 'id', remainder: true)

        ch_decompressed_bed.subscribe { r ->
            // bed is optional, so the input vcf marks the presence of the right side
            if (r.output == null || r.vcf == null) {
                error("VCF_FILTER_SURVIVOR_BCFTOOLS: decompressed vcf and input have an unmatched element for id '${r.id}'.")
            }
        }

        ch_filtered_vcf = SURVIVOR_FILTER(
            ch_decompressed_bed.map { r ->
                r + record(
                    vcf_file: r.output,
                    minsv: minsv,
                    maxsv: maxsv,
                    minallelefreq: minallelefreq,
                    minnumreads: minnumreads,
                    output_prefix: "${r.id}.survivor",
                )
            }
        )
    }

    // Filter expressions are passed to bcftools filter through args, e.g. '-e "QUAL<20"'
    if ('bcftools' in tools_to_use) {
        ch_filtered_vcf = BCFTOOLS_FILTER(
            ch_filtered_vcf.map { r -> r + args + record(output_prefix: "${r.id}.bcftools") }
        )
    }

    ch_compressed = HTSLIB_BGZIPTABIX_COMPRESS(
        ch_filtered_vcf.map { r ->
            r + record(
                infile: r.vcf,
                action: 'compress',
                make_index: true,
                out_ext: 'vcf',
                htslib_bgziptabix_args: args.htslib_bgziptabix_compress_args,
                tabix_args: args.tabix_compress_args,
            )
        }
    )

    ch_compressed.subscribe { r ->
        if (r.output == null || r.index == null) {
            error("VCF_FILTER_SURVIVOR_BCFTOOLS: vcf and tbi have an unmatched element for id '${r.id}'.")
        }
    }

    emit:
    vcf: Channel<FilteredVcf> = ch_compressed.map { r -> record(id: r.id, vcf: r.output, tbi: r.index) }
}

record VcfSample {
    id: String
    vcf: Path
    bed: Path?
}

record FilterArgs {
    htslib_bgziptabix_decompress_args: String?
    bcftools_filter_args: String?
    htslib_bgziptabix_compress_args: String?
    tabix_compress_args: String?
}

record FilteredVcf {
    id: String
    vcf: Path
    tbi: Path?
}
