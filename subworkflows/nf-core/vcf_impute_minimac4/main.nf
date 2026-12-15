// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { MINIMAC4_COMPRESSREF                    } from '../../../modules/nf-core/minimac4/compressref/main'
include { MINIMAC4_IMPUTE                         } from '../../../modules/nf-core/minimac4/impute/main'
include { GLIMPSE2_LIGATE                         } from '../../../modules/nf-core/glimpse2/ligate/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_PHASE  } from '../../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_LIGATE } from '../../../modules/nf-core/bcftools/index/main'

workflow VCF_IMPUTE_MINIMAC4 {
    take:
    ch_input: Channel<ImputeSample>
    ch_panel: Channel<ImputePanel>
    ch_chunks: Channel<ImputeChunk>
    ch_map: Channel<ImputeMap>
    args: Minimac4Args

    main:
    ch_panel_kind = ch_panel.map { p ->
        def name = "${p.panel}"
        def kind = name ==~ /.*\.(vcf|bcf)(\.gz)?$/ ? 'vcf' : name.endsWith('.msav') ? 'msav' : null
        if (kind == null) {
            error("ERROR: ch_panel files must be either VCF/BCF or MSAV.")
        }
        p + record(kind: kind)
    }

    // Compress reference panel to MSAV format
    ch_compressed = MINIMAC4_COMPRESSREF(
        ch_panel_kind
            .filter { p -> p.kind == 'vcf' }
            .map { p -> args + record(id: "${p.id}_${p.chr}", ref: p.panel, ref_index: p.index) }
    )

    ch_panel_msav = ch_compressed
        .join(ch_panel_kind.map { p -> record(id: "${p.id}_${p.chr}", panel_id: p.id, chr: p.chr) }, by: 'id')
        .map { r -> record(id: r.panel_id, chr: r.chr, msav: r.msav) }
        .mix(ch_panel_kind.filter { p -> p.kind == 'msav' }.map { p -> record(id: p.id, chr: p.chr, msav: p.panel) })

    // Panels, maps and chunks are matched on panel id and chromosome; every chunk carries its panel's chunk count
    ch_chunk_counts = ch_chunks
        .map { c -> tuple("${c.id}:${c.chr}", c) }
        .groupBy()
        .map { key, items -> record(key: key, region_size: items.size()) }

    ch_panel_impute = ch_panel_msav
        .map { p -> record(key: "${p.id}:${p.chr}", panel: p.id, chr: p.chr, ref_msav: p.msav) }
        .join(ch_chunks.map { c -> record(key: "${c.id}:${c.chr}", regionout: c.regionout) }, by: 'key')
        .join(ch_map.map { m -> record(key: "${m.id}:${m.chr}", map: m.map) }, by: 'key')
        .join(ch_chunk_counts, by: 'key')

    ch_panel_impute
        .collect()
        .subscribe { rows ->
            if (rows.isEmpty()) {
                error("ERROR: join operation resulted in an empty channel. Please provide a valid ch_posfile, ch_chunks and ch_map channel as input.")
            }
        }

    // Prepare input channels for MINIMAC4
    ch_minimac4_input = ch_input
        .combine(ch_panel_impute)
        .map { r, p ->
            def region_padded = p.regionout
            if (p.regionout.contains(':')) {
                def chr = p.regionout.tokenize(':')[0]
                def bounds = p.regionout.tokenize(':')[1].tokenize('-')
                // Zero-pad start and end to 10 digits
                def pos = bounds.collect { s -> ('0000000000' + s).substring(s.length()) }
                region_padded = "${chr}:${pos.join('-')}"
            }
            p + args + record(
                id: "${r.id}_${p.panel}_${p.chr}_${region_padded.replace(':', '-')}",
                group_id: "${r.id}_${p.panel}_${p.chr}",
                sample_id: r.id,
                group_panel: p.panel,
                group_chr: p.chr,
                target_vcf: r.vcf,
                target_index: r.tbi,
                region: p.regionout,
                write_sites: false,
            )
        }

    // Perform imputation
    ch_imputed = MINIMAC4_IMPUTE(ch_minimac4_input).join(ch_minimac4_input, by: 'id')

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
    panel: Path
    index: Path?
}

record ImputeChunk {
    id: String
    chr: String
    regionout: String
}

record ImputeMap {
    id: String
    chr: String
    map: Path
}

record Minimac4Args {
    minimac4_compressref_args: String?
    minimac4_impute_args: String?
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
