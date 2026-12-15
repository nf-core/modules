// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BCFTOOLS_CONCAT   } from '../../../modules/nf-core/bcftools/concat/main'
include { BCFTOOLS_SORT     } from '../../../modules/nf-core/bcftools/sort/main'
include { HTSLIB_BGZIPTABIX } from '../../../modules/nf-core/htslib/bgziptabix/main'

workflow VCF_GATHER_BCFTOOLS {
    take:
    ch_vcfs: Channel<VcfChunk>
    sort: Boolean
    args: VcfGatherArgs

    main:
    // Chunks of one group share group_id and count; the group is complete once count chunks arrived
    ch_grouped = ch_vcfs
        .map { r -> tuple(r.group_id, r.count, record(vcf: r.vcf, index: r.index)) }
        .groupBy()
        .map { key, items ->
            def sorted = items.toSorted { i -> "${i.vcf}" }
            record(
                id: key,
                vcfs: sorted.collect { i -> i.vcf }.toList(),
                tbi: sorted.findAll { i -> i.index != null }.collect { i -> i.index }.toList(),
            )
        }

    // Concatenate vcf with more than one record
    ch_concat = BCFTOOLS_CONCAT(
        ch_grouped
            .filter { r -> r.vcfs.size() > 1 }
            .map { r -> r + args + record(output_prefix: "${r.id}.concat") }
    )

    ch_vcf_concat = ch_grouped
        .filter { r -> r.vcfs.size() == 1 }
        .map { r -> record(id: r.id, vcf: r.vcfs[0]) }
        .mix(ch_concat)

    if (sort) {
        ch_tabix_input = BCFTOOLS_SORT(
            ch_vcf_concat.map { r -> r + args + record(output_prefix: "${r.id}.sorted") }
        ).map { r -> record(id: r.id, vcf: r.vcf) }
    }
    else {
        ch_tabix_input = ch_vcf_concat
    }

    ch_tabix = HTSLIB_BGZIPTABIX(
        ch_tabix_input.map { r ->
            r + args + record(infile: r.vcf, action: 'compress', make_index: true, out_ext: 'vcf')
        }
    )

    emit:
    vcf: Channel<GatheredVcf> = ch_tabix.map { r -> record(id: r.id, vcf: r.output, index: r.index) }
}

record VcfChunk {
    id: String
    group_id: String
    vcf: Path
    index: Path?
    count: Integer
}

record VcfGatherArgs {
    bcftools_concat_args: String?
    bcftools_sort_args: String?
    htslib_bgziptabix_args: String?
    tabix_args: String?
}

record GatheredVcf {
    id: String
    vcf: Path
    index: Path?
}
