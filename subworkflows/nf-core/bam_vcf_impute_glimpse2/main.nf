// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { GLIMPSE2_CHUNK                          } from '../../../modules/nf-core/glimpse2/chunk/main'
include { GLIMPSE2_SPLITREFERENCE                 } from '../../../modules/nf-core/glimpse2/splitreference/main'
include { GLIMPSE2_PHASE                          } from '../../../modules/nf-core/glimpse2/phase/main'
include { GLIMPSE2_LIGATE                         } from '../../../modules/nf-core/glimpse2/ligate/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_PHASE  } from '../../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_LIGATE } from '../../../modules/nf-core/bcftools/index/main'

workflow BAM_VCF_IMPUTE_GLIMPSE2 {
    take:
    ch_input: Channel<TargetInput>
    ch_ref: Channel<RefPanel>
    ch_chunks: Channel<ChunkRegion>
    ch_map: Channel<GeneticMap>
    fasta: Value<FastaRef>
    chunk: Boolean                  // activate/deactivate chunking step
    chunk_model: String             // model for chunking
    splitreference: Boolean         // activate/deactivate split reference step
    args: Glimpse2Args

    main:
    chunks = ch_chunks

    // Panels, chunks and maps are matched on panel id and chromosome
    ref_map = ch_ref
        .map { p -> p + record(key: "${p.id}:${p.chr}", panel: p.id) }
        .join(ch_map.map { m -> record(key: "${m.id}:${m.chr}", map: m.map) }, by: 'key')

    if (chunk == true) {
        // Error if pre-defined chunks are provided when chunking is activated
        ch_chunks
            .filter { c -> c.regionin || c.regionout }
            .subscribe { _c ->
                error("ERROR: Cannot provide pre-defined chunks (regionin) when chunk=true. Please either set chunk=false to use provided chunks, or remove input chunks to enable automatic chunking.")
            }

        // Chunk reference panel
        chunked = GLIMPSE2_CHUNK(
            ref_map.map { p ->
                p + args + record(
                    id: p.key,
                    input: p.vcf,
                    input_index: p.csi,
                    model: chunk_model,
                    output_prefix: "${p.panel}_${p.chr}_chunk",
                )
            }
        )

        chunks = chunked
            .join(ref_map.map { p -> record(id: p.key, panel: p.panel, chr: p.chr) }, by: 'id')
            .flatMap { r ->
                r.chunk_chr
                    .splitCsv(
                        header: ['ID', 'Chr', 'RegionBuf', 'RegionCnk', 'WindowCm', 'WindowMb', 'NbTotVariants', 'NbComVariants'],
                        sep: '\t',
                        skip: 0,
                    )
                    .collect { row ->
                        record(id: r.panel, chr: r.chr, regionin: row['RegionBuf'], regionout: row['RegionCnk'])
                    }
            }
    }

    chunks
        .filter { c -> c.regionin && c.regionout }
        .collect()
        .subscribe { rows ->
            if (rows.isEmpty()) {
                error("ERROR: ch_chunks channel is empty. Please provide a valid channel or set chunk parameter to true.")
            }
        }

    // Every chunk carries the number of chunks of its panel and chromosome and gets a composite id
    // (<panel>_<chr>_<padded region>)
    split_input = chunks
        .map { c -> tuple("${c.id}:${c.chr}", c) }
        .groupBy()
        .flatMap { key, items ->
            items.collect { c -> record(key: key, region_size: items.size(), chunk_region: c) }
        }
        .join(ref_map, by: 'key')
        .map { p ->
            def chr = p.chunk_region.regionout.tokenize(':')[0]
            def region = p.chunk_region.regionout.tokenize(':')[1]
            // Zero-pad start and end to 10 digits
            def pos = region.tokenize('-').collect { s -> ('0000000000' + s).substring(s.length()) }
            p + record(
                id: "${p.panel}_${p.chr}_${chr}-${pos.join('-')}",
                reference: p.vcf,
                reference_index: p.csi,
                input_region: p.chunk_region.regionin,
                output_region: p.chunk_region.regionout,
            )
        }

    if (splitreference == true) {
        // Split reference panel in bin files; everything is provided by the bin file
        split = GLIMPSE2_SPLITREFERENCE(
            split_input.map { p -> p + args }
        )

        chunks_panel_map = split
            .join(split_input, by: 'id')
            .map { p ->
                p + record(
                    input_region: null,
                    output_region: null,
                    reference: p.bin_ref,
                    reference_index: null,
                    map: null,
                )
            }
    }
    else {
        chunks_panel_map = split_input.map { p -> p + record(bin_ref: null) }
    }

    chunks_panel_map
        .collect()
        .subscribe { rows ->
            if (rows.isEmpty()) {
                error("ERROR: join operation resulted in an empty channel. Please provide a valid ch_chunks and ch_map channel as input.")
            }
        }

    phase_input = ch_input
        .combine(chunks_panel_map)
        .combine(fasta)
        .map { r, p, fa ->
            def id = "${r.id}_${p.id}"
            p + args + record(
                id: id,
                group_id: "${r.id}_${p.panel}_${p.chr}",
                sample_id: r.id,
                input: [r.input],
                input_index: [r.input_index],
                bamlist: r.bamlist,
                samples_file: r.samples_file,
                fasta_reference: fa.fasta,
                fasta_reference_index: fa.fai,
                output_suffix: "bcf",
                output_prefix: id,
            )
        }

    // Impute with Glimpse2
    phased = GLIMPSE2_PHASE(phase_input).join(phase_input, by: 'id')

    // Index phased file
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
        .map { r ->
            def item = record(
                sample_id: r.sample_id,
                group_panel: r.panel,
                group_chr: r.chr,
                vcf: r.phased_variants,
                index: r.index,
            )
            tuple(r.group_id, r.region_size, item)
        }
        .groupBy()
        .map { group_id, items ->
            def sorted = items.toSorted { i -> i.vcf.name }
            record(id: group_id, sample_id: sorted[0].sample_id, group_panel: sorted[0].group_panel, group_chr: sorted[0].group_chr, vcfs: sorted.collect { i -> i.vcf }.toList(), indexes: sorted.collect { i -> i.index }.toList())
        }

    ligated = GLIMPSE2_LIGATE(
        ligate_input
            .filter { r -> r.vcfs.size() > 1 }
            .map { r -> r + args + record(input_list: r.vcfs, input_index: r.indexes) }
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
    chunks: Channel<ChunkRegion> = chunks
    vcf_index: Channel<ImputedVcf> = ch_vcf_index
}

record TargetInput {
    id: String
    input: Path         // CRAM, BAM or VCF/BCF
    input_index: Path
    bamlist: Path?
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

record FastaRef {
    fasta: Path?
    fai: Path?
}

record Glimpse2Args {
    glimpse2_chunk_args: String?
    glimpse2_splitreference_args: String?
    glimpse2_phase_args: String?
    glimpse2_ligate_args: String?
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
