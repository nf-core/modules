// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BCFTOOLS_MPILEUP    } from '../../../modules/nf-core/bcftools/mpileup/main'
include { BCFTOOLS_MERGE      } from '../../../modules/nf-core/bcftools/merge/main'
include { BCFTOOLS_ANNOTATE   } from '../../../modules/nf-core/bcftools/annotate/main'
include { VCF_GATHER_BCFTOOLS } from '../vcf_gather_bcftools/main'

workflow BAM_VARIANT_CALLING_MPILEUP_BCFTOOLS {
    take:
    ch_bam: Channel<BamSample>
    ch_posfile: Channel<Posfile>
    fasta: Value<Reference>
    sort_region_gather: Boolean
    annotate: Boolean
    args: MpileupVariantCallingArgs

    main:
    ch_mpileup = ch_bam
        .combine(ch_posfile)
        .combine(fasta)
        .map { b, p, ref ->
            p + ref + args + record(
                id: "${b.id}_${p.id}",
                sample_id: b.id,
                posfile_id: p.id,
                bam: b.bam,
                intervals_mpileup: p.posfile,
                intervals_call: p.posfile,
                save_mpileup: false,
            )
        }

    val_posfile_count = ch_posfile.collect().map { posfiles -> posfiles.size() }

    mpileup = BCFTOOLS_MPILEUP(ch_mpileup).join(ch_mpileup, by: 'id')

    // Group the per-sample vcfs of each panel and chromosome; single-sample groups skip the merge
    ch_all_vcf = mpileup
        .map { r -> tuple(r.posfile_id, r) }
        .groupBy()
        .map { posfile_id, items ->
            def sorted = items.toSorted { i -> i.sample_id }
            record(
                id: posfile_id,
                panel_id: sorted[0].panel_id,
                chr: sorted[0].chr,
                vcfs: sorted.collect { i -> i.vcf }.toList(),
                indexes: sorted.findAll { i -> i.index != null }.collect { i -> i.index }.toList(),
            )
        }

    // Merge VCFs of all individuals
    merged = BCFTOOLS_MERGE(
        ch_all_vcf
            .filter { r -> r.vcfs.size() > 1 }
            .combine(fasta)
            .map { r, ref -> r + ref + args + record(tbis: r.indexes) }
    ).join(ch_all_vcf, by: 'id')

    ch_to_concat = ch_all_vcf
        .filter { r -> r.vcfs.size() == 1 }
        .map { r -> record(id: r.id, panel_id: r.panel_id, vcf: r.vcfs[0], index: r.indexes.isEmpty() ? null : r.indexes[0]) }
        .mix(merged)

    // Merge all chromosomes of a panel
    gathered = VCF_GATHER_BCFTOOLS(
        ch_to_concat
            .combine(count: val_posfile_count)
            .map { r -> r + record(group_id: r.panel_id) },
        sort_region_gather,
        args,
    )

    if (annotate) {
        // Annotate the variants
        annotated = BCFTOOLS_ANNOTATE(
            gathered.map { r ->
                r + args + record(input: r.vcf, output_prefix: "${r.id}_annotated")
            }
        )
        ch_output = annotated
    }
    else {
        // Output without annotation
        ch_output = gathered
    }

    emit:
    vcf_index: Channel<VcfIndex> = ch_output
}

record BamSample {
    id: String
    bam: Path
    bai: Path?
}

record Posfile {
    id: String
    panel_id: String
    chr: String
    posfile: Path
}

record Reference {
    fasta: Path
    fai: Path?
}

record MpileupVariantCallingArgs {
    bcftools_mpileup_args: String?
    bcftools_call_args: String?
    bcftools_view_args: String?
    bcftools_merge_args: String?
    bcftools_concat_args: String?
    bcftools_sort_args: String?
    htslib_bgziptabix_args: String?
    tabix_args: String?
    bcftools_annotate_args: String?
}

record VcfIndex {
    id: String
    vcf: Path
    index: Path?
}
