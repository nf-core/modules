// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { GLIMPSE_CHUNK                           } from '../../../modules/nf-core/glimpse/chunk/main'
include { GLIMPSE_PHASE                           } from '../../../modules/nf-core/glimpse/phase/main'
include { GLIMPSE_LIGATE                          } from '../../../modules/nf-core/glimpse/ligate/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_PHASE  } from '../../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_LIGATE } from '../../../modules/nf-core/bcftools/index/main'

workflow VCF_IMPUTE_GLIMPSE {
    take:
    vcf: Channel<TargetVcf>
    ref: Channel<RefPanel>
    chunks: Channel<ChunkRegion>
    map: Channel<GeneticMap>
    chunk: Boolean
    args: GlimpseArgs

    main:
    ch_chunks = chunks

    if (chunk == true) {
        // Error if pre-defined chunks are provided when chunking is activated
        chunks
            .filter { c -> c.regionin || c.regionout }
            .subscribe { _c ->
                error("ERROR: Cannot provide pre-defined chunks (regionin) when chunk=true. Please either set chunk=false to use provided chunks, or remove input chunks to enable automatic chunking.")
            }

        chunked = GLIMPSE_CHUNK(
            ref.map { p ->
                p + args + record(
                    id: "${p.id}:${p.chr}",
                    input: p.vcf,
                    input_index: p.csi,
                    output_prefix: "${p.id}_${p.chr}_chunk",
                )
            }
        )

        ch_chunks = chunked
            .join(ref.map { p -> record(id: "${p.id}:${p.chr}", panel: p.id, chr: p.chr) }, by: 'id')
            .flatMap { r ->
                r.chunk_chr
                    .splitCsv(header: ['ID', 'Chr', 'RegionIn', 'RegionOut', 'Size1', 'Size2'], sep: '\t', skip: 0)
                    .collect { row ->
                        record(id: r.panel, chr: r.chr, regionin: row['RegionIn'], regionout: row['RegionOut'])
                    }
            }
    }

    ch_chunks
        .filter { c -> c.regionin && c.regionout }
        .collect()
        .subscribe { rows ->
            if (rows.isEmpty()) {
                error("ERROR: ch_chunks channel is empty. Please provide a valid channel or set chunk parameter to true.")
            }
        }

    // Panels, maps and chunks are matched on panel id and chromosome; every chunk carries its panel's chunk count
    ch_chunk_counts = ch_chunks
        .map { c -> tuple("${c.id}:${c.chr}", c) }
        .groupBy()
        .map { key, items -> record(key: key, region_size: items.size()) }

    ch_chunks_panel_map = ref
        .map { p -> record(key: "${p.id}:${p.chr}", panel: p.id, chr: p.chr, ref_vcf: p.vcf, ref_index: p.csi) }
        .join(map.map { m -> record(key: "${m.id}:${m.chr}", map: m.map) }, by: 'key')
        .join(ch_chunks.map { c -> record(key: "${c.id}:${c.chr}", regionin: c.regionin, regionout: c.regionout) }, by: 'key')
        .join(ch_chunk_counts, by: 'key')

    ch_chunks_panel_map
        .collect()
        .subscribe { rows ->
            if (rows.isEmpty()) {
                error("ERROR: join operation resulted in an empty channel. Please provide a valid ch_chunks and ch_map channel as input.")
            }
        }

    phase_input = vcf
        .combine(ch_chunks_panel_map)
        .map { r, p ->
            def chr = p.regionout.tokenize(':')[0]
            def region = p.regionout.tokenize(':')[1]
            def start = region.tokenize('-')[0]
            def end = region.tokenize('-')[1]
            def start_zeros = "0000000000${start}"
            def end_zeros = "0000000000${end}"
            def regionout_padded = "${chr}:${start_zeros.substring(start_zeros.length() - 10)}-${end_zeros.substring(end_zeros.length() - 10)}"
            def id = "${r.id}_${p.panel}_${p.chr}_${regionout_padded.replace(':', '-')}"
            record(
                id: id,
                group_id: "${r.id}_${p.panel}_${p.chr}",
                sample_id: r.id,
                group_panel: p.panel,
                group_chr: p.chr,
                region_size: p.region_size,
                input: r.vcf,
                input_index: r.csi,
                samples_file: r.samples_file,
                reference: p.ref_vcf,
                reference_index: p.ref_index,
                map: p.map,
                input_region: p.regionin,
                output_region: p.regionout,
                extension: 'vcf.gz',
                glimpse_phase_args: args.glimpse_phase_args,
                output_prefix: id,
            )
        }

    phased = GLIMPSE_PHASE(phase_input).join(phase_input, by: 'id')

    phase_index = BCFTOOLS_INDEX_PHASE(
        phased.map { r ->
            record(id: r.id, vcf: r.phased_variants, bcftools_index_args: args.bcftools_index_phase_args)
        }
    )

    ch_phased = phased.join(phase_index, by: 'id', remainder: true)

    ch_phased.subscribe { r ->
        if (r.phased_variants == null || r.index == null) {
            error("ERROR: phased VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    ligate_input = ch_phased
        .map { r -> tuple(r.group_id, r.region_size, record(sample_id: r.sample_id, group_panel: r.group_panel, group_chr: r.group_chr, vcf: r.phased_variants, index: r.index)) }
        .groupBy()
        .map { group_id, items ->
            def sorted = items.toSorted { i -> i.vcf.name }
            record(id: group_id, sample_id: sorted[0].sample_id, group_panel: sorted[0].group_panel, group_chr: sorted[0].group_chr, vcfs: sorted.collect { i -> i.vcf }.toList(), indexes: sorted.collect { i -> i.index }.toList())
        }

    ligated = GLIMPSE_LIGATE(
        ligate_input.filter { r -> r.vcfs.size() > 1 }.map { r ->
            r + args + record(
                input_list: r.vcfs,
                input_index: r.indexes.toSet(),
                extension: 'vcf.gz',
                output_prefix: "${r.id}_ligate",
            )
        }
    ).join(ligate_input, by: 'id')

    ligate_index = BCFTOOLS_INDEX_LIGATE(
        ligated.map { r ->
            record(id: r.id, vcf: r.merged_variants, bcftools_index_args: args.bcftools_index_ligate_args)
        }
    )

    ch_joined = ligated.join(ligate_index, by: 'id', remainder: true)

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
    chunks: Channel<ChunkRegion> = ch_chunks
    vcf_index: Channel<ImputedVcf> = ch_vcf_index
}

record TargetVcf {
    id: String
    vcf: Path
    csi: Path
    samples_file: Path?
}

record RefPanel {
    id: String
    chr: String
    vcf: Path
    csi: Path
    region: String
}

record ChunkRegion {
    id: String
    chr: String
    regionin: String?
    regionout: String?
}

record GeneticMap {
    id: String
    chr: String
    map: Path?
}

record GlimpseArgs {
    glimpse_chunk_args: String?
    glimpse_phase_args: String?
    glimpse_ligate_args: String?
    bcftools_index_phase_args: String?
    bcftools_index_ligate_args: String?
}

record ImputedVcf {
    id: String
    panel: String
    chr: String
    vcf: Path
    index: Path
}
