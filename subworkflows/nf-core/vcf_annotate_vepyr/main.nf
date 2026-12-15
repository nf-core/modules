// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Optionally download a cache and normalise a VCF, then annotate it with vepyr

nextflow.enable.types = true

include { BCFTOOLS_NORM        } from '../../../modules/nf-core/bcftools/norm/main'
include { HUGGINGFACE_DOWNLOAD } from '../../../modules/nf-core/huggingface/download/main'
include { VEPYR_ANNOTATE       } from '../../../modules/nf-core/vepyr/annotate/main'

workflow VCF_ANNOTATE_VEPYR {
    take:
    ch_vcf: Channel<VcfSample>
    cache: Path?
    fasta: Value<Reference>
    cache_version: Integer?
    plugin_cache: Path?
    normalize: Boolean
    hf_repo: String?
    args: VepyrArgs

    main:
    if (hf_repo) {
        if (cache) {
            error("VCF_ANNOTATE_VEPYR: set either cache or hf_repo, not both.")
        }
        def dataset = hf_repo.startsWith('datasets/') ? hf_repo : "datasets/${hf_repo}"
        // One cache download is shared across all input samples
        def hf_input = args + record(id: hf_repo.tokenize('/').last(), hf_repo: dataset)
        ch_annotate_cache = HUGGINGFACE_DOWNLOAD(hf_input).map { r -> r.output }
    }
    else {
        if (!cache) {
            error("VCF_ANNOTATE_VEPYR: no cache given, set cache or hf_repo.")
        }
        ch_annotate_cache = channel.value(cache)
    }

    ch_annotate_input = ch_vcf

    if (normalize) {
        ch_norm = BCFTOOLS_NORM(
            ch_vcf.combine(fasta).map { r, ref -> r + ref + args }
        )

        // Without --write-index bcftools/norm emits no index; VEPYR_ANNOTATE then builds one
        ch_annotate_input = ch_norm.map { r -> record(id: r.id, vcf: r.vcf, tbi: r.index) }
    }

    def vepyr_opts = record(cache_version: cache_version, plugin_cache: plugin_cache)

    ch_annotated = VEPYR_ANNOTATE(
        ch_annotate_input
            .combine(cache: ch_annotate_cache)
            .combine(fasta)
            .map { r, ref -> r + ref + args + vepyr_opts }
    )

    ch_annotated.subscribe { r ->
        if (r.vcf == null || r.tbi == null) {
            error("VCF_ANNOTATE_VEPYR: vcf and tbi have an unmatched element for id '${r.id}'.")
        }
    }

    emit:
    vcf_tbi: Channel<AnnotatedVcf> = ch_annotated
}

record VcfSample {
    id: String
    vcf: Path
    tbi: Path?
}

record Reference {
    fasta: Path
    fai: Path?
    gzi: Path?
}

record VepyrArgs {
    bcftools_norm_args: String?
    huggingface_download_args: String?
    vepyr_annotate_args: String?
    tabix_args: String?
}

record AnnotatedVcf {
    id: String
    vcf: Path
    tbi: Path
}
