// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BEAGLE5_BEAGLE                          } from '../../../modules/nf-core/beagle5/beagle/main'
include { BCFTOOLS_VIEW                           } from '../../../modules/nf-core/bcftools/view/main'
include { GLIMPSE2_LIGATE                         } from '../../../modules/nf-core/glimpse2/ligate/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_PHASE  } from '../../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_LIGATE } from '../../../modules/nf-core/bcftools/index/main'

workflow VCF_IMPUTE_BEAGLE5 {
    take:
    ch_input: Channel<ImputeSample>
    ch_panel: Channel<ImputePanel>
    ch_chunks: Channel<ImputeChunk>
    ch_map: Channel<ImputeMap>
    args: Beagle5Args

    main:

    // Branch input files based on format
    ch_input_kind = ch_input.map { r ->
        def name = "${r.vcf}"
        def kind = name.endsWith('.bcf') || name.endsWith('.bcf.gz')
            ? 'bcf'
            : name.endsWith('.vcf') || name.endsWith('.vcf.gz') ? 'vcf' : null
        if (kind == null) {
            error("ERROR: ${r.vcf.name} in ch_input channel must be in VCF or BCF format.")
        }
        record(id: r.id, vcf: r.vcf, tbi: r.tbi, kind: kind)
    }

    // Convert BCF to VCF if necessary
    ch_converted = BCFTOOLS_VIEW(
        ch_input_kind.filter { r -> r.kind == 'bcf' }.map { r -> r + args + record(index: r.tbi) }
    )

    // Combine VCF files
    ch_ready_vcf = ch_input_kind
        .filter { r -> r.kind == 'vcf' }
        .map { r -> record(id: r.id, vcf: r.vcf, tbi: r.tbi) }
        .mix(
            ch_converted.map { r ->
                if (r.index == null) {
                    error("ERROR: BCFTOOLS_VIEW produced no index for ${r.id}; add a --write-index option to bcftools_view_args.")
                }
                record(id: r.id, vcf: r.vcf, tbi: r.index)
            }
        )

    // Panels, maps and chunks are matched on panel id and chromosome; every chunk carries its panel's chunk count
    ch_chunk_counts = ch_chunks
        .map { c -> tuple("${c.id}:${c.chr}", c) }
        .groupBy()
        .map { key, items -> record(key: key, region_size: items.size()) }

    ch_panel_map = ch_panel
        .map { p -> record(key: "${p.id}:${p.chr}", panel: p.id, chr: p.chr, panel_vcf: p.panel_vcf, panel_index: p.panel_index) }
        .join(ch_map.map { m -> record(key: "${m.id}:${m.chr}", map: m.map) }, by: 'key')
        .join(ch_chunks.map { c -> record(key: "${c.id}:${c.chr}", regionout: c.regionout) }, by: 'key')
        .join(ch_chunk_counts, by: 'key')

    ch_panel_map
        .collect()
        .subscribe { rows ->
            if (rows.isEmpty()) {
                error("ERROR: join operation resulted in an empty channel. Please provide a valid ch_panel and ch_map channel as input.")
            }
        }

    // Prepare input channels for BEAGLE5 by combining VCF, panel, and map files
    ch_beagle_input = ch_ready_vcf
        .combine(ch_panel_map)
        .map { r, p ->
            def region_padded = p.regionout
            if (p.regionout.contains(':')) {
                def region = p.regionout.tokenize(':')[1]
                def start_zeros = "0000000000${region.tokenize('-')[0]}"
                def end_zeros = "0000000000${region.tokenize('-')[1]}"
                region_padded = "${p.regionout.tokenize(':')[0]}:${start_zeros.substring(start_zeros.length() - 10)}-${end_zeros.substring(end_zeros.length() - 10)}"
            }
            record(
                id: "${r.id}_${p.panel}_${p.chr}_${region_padded.replace(':', '-')}",
                group_id: "${r.id}_${p.panel}_${p.chr}",
                sample_id: r.id,
                group_panel: p.panel,
                group_chr: p.chr,
                region_size: p.region_size,
                vcf: r.vcf,
                vcf_index: r.tbi,
                refpanel: p.panel_vcf,
                refpanel_index: p.panel_index,
                genmap: p.map,
                region: p.regionout,
                beagle5_beagle_args: args.beagle5_beagle_args,
            )
        }

    // Run BEAGLE5 imputation
    ch_imputed = BEAGLE5_BEAGLE(ch_beagle_input).join(ch_beagle_input.map { r -> record(id: r.id, group_id: r.group_id, sample_id: r.sample_id, group_panel: r.group_panel, group_chr: r.group_chr, region_size: r.region_size) }, by: 'id')

    ch_index_phase = BCFTOOLS_INDEX_PHASE(
        ch_imputed.map { r -> r + record(bcftools_index_args: args.bcftools_index_phase_args) }
    )

    ch_phased = ch_imputed.join(ch_index_phase, by: 'id', remainder: true)

    ch_phased.subscribe { r ->
        if (r.vcf == null || r.index == null) {
            error("ERROR: phased VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    ligate_input = ch_phased
        .map { r -> tuple(r.group_id, r.region_size, record(sample_id: r.sample_id, group_panel: r.group_panel, group_chr: r.group_chr, vcf: r.vcf, index: r.index)) }
        .groupBy()
        .map { group_id, items ->
            def sorted = items.toSorted { i -> i.vcf.name }
            record(id: group_id, sample_id: sorted[0].sample_id, group_panel: sorted[0].group_panel, group_chr: sorted[0].group_chr, vcfs: sorted.collect { i -> i.vcf }.toList(), indexes: sorted.collect { i -> i.index }.toList())
        }

    ch_ligated = GLIMPSE2_LIGATE(
        ligate_input
            .filter { r -> r.vcfs.size() > 1 }
            .map { r -> r + args + record(input_list: r.vcfs, input_index: r.indexes) }
    ).join(ligate_input, by: 'id')

    ch_index_ligate = BCFTOOLS_INDEX_LIGATE(
        ch_ligated.map { r ->
            record(id: r.id, vcf: r.merged_variants, bcftools_index_args: args.bcftools_index_ligate_args)
        }
    )

    ch_joined = ch_ligated.join(ch_index_ligate, by: 'id', remainder: true)

    ch_joined.subscribe { r ->
        if (r.merged_variants == null || r.index == null) {
            error("ERROR: ligated VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    ch_vcf_index = ch_joined
        .map { r -> record(id: r.sample_id, panel: r.group_panel, chr: r.group_chr, vcf: r.merged_variants, index: r.index) }
        .mix(
            ligate_input.filter { r -> r.vcfs.size() == 1 }.map { r ->
                record(id: r.sample_id, panel: r.group_panel, chr: r.group_chr, vcf: r.vcfs[0], index: r.indexes[0])
            }
        )

    emit:
    vcf_index: Channel<ImputedVcf> = ch_vcf_index
}

record ImputeSample {
    id: String
    vcf: Path
    tbi: Path
}

record ImputePanel {
    id: String
    chr: String
    panel_vcf: Path?
    panel_index: Path?
}

record ImputeChunk {
    id: String
    chr: String
    regionout: String
}

record ImputeMap {
    id: String
    chr: String
    map: Path?
}

record Beagle5Args {
    bcftools_view_args: String?
    beagle5_beagle_args: String?
    bcftools_index_phase_args: String?
    glimpse2_ligate_args: String?
    bcftools_index_ligate_args: String?
}

record ImputedVcf {
    id: String
    panel: String
    chr: String
    vcf: Path
    index: Path
}
