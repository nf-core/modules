// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { GLIMPSE2_CHUNK                          } from '../../../modules/nf-core/glimpse2/chunk/main'
include { SHAPEIT5_PHASECOMMON                    } from '../../../modules/nf-core/shapeit5/phasecommon/main'
include { SHAPEIT5_LIGATE                         } from '../../../modules/nf-core/shapeit5/ligate/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_PHASE  } from '../../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_LIGATE } from '../../../modules/nf-core/bcftools/index/main'

workflow VCF_PHASE_SHAPEIT5 {
    take:
    ch_input: Channel<PhaseInput>
    chunk_model: String
    args: PhaseArgs

    main:
    without_chunks = ch_input.filter { r -> r.chunks.isEmpty() }
    with_chunks = ch_input.filter { r -> !r.chunks.isEmpty() }

    chunked = GLIMPSE2_CHUNK(
        without_chunks.map { r ->
            r + args + record(input: r.vcf, input_index: r.index, map: r.gmap, model: chunk_model)
        }
    )

    ch_new_chunks = chunked.map { r ->
        def rows = r.chunk_chr.splitCsv(
            header: ['ID', 'Chr', 'RegionBuf', 'RegionCnk', 'WindowCm', 'WindowMb', 'NbTotVariants', 'NbComVariants'],
            sep: '\t',
            skip: 0,
        )
        record(id: r.id, new_chunks: rows.collect { row -> row['RegionBuf'] }.toList())
    }

    ch_chunks = ch_new_chunks.flatMap { r ->
        r.new_chunks.collect { regionout -> record(id: r.id, regionout: regionout) }
    }

    // Samples without chunks get the chunks computed above
    chunk_join = without_chunks.join(ch_new_chunks, by: 'id', remainder: true)

    chunk_join.subscribe { r ->
        if (r.vcf == null || r.new_chunks == null) {
            error("VCF_PHASE_SHAPEIT5: input and chunk results have an unmatched element for id '${r.id}'.")
        }
    }

    ch_parameters = with_chunks
        .map { r -> r + record(new_chunks: r.chunks) }
        .mix(chunk_join)

    // One record per chunk, with the region in the id
    ch_phase_input = ch_parameters.flatMap { r ->
        r.new_chunks.collect { regionbuf ->
            r + args + record(
                id: "${r.id}_${paddedRegion(regionbuf).replace(':', '-')}",
                group_id: r.id,
                region_size: r.new_chunks.size(),
                region: regionbuf,
                input: r.vcf,
                input_index: r.index,
                map: r.gmap,
            )
        }
    }

    ch_chunk_groups = ch_phase_input.map { r ->
        record(id: r.id, group_id: r.group_id, region_size: r.region_size)
    }

    phased = SHAPEIT5_PHASECOMMON(ch_phase_input).join(ch_chunk_groups, by: 'id')

    phased_index = BCFTOOLS_INDEX_PHASE(
        phased.map { r ->
            record(id: r.id, vcf: r.phased_variant, bcftools_index_args: args.bcftools_index_phase_args)
        }
    )

    ch_phased = phased.join(phased_index, by: 'id', remainder: true)

    ch_phased.subscribe { r ->
        if (r.phased_variant == null || r.index == null) {
            error("VCF_PHASE_SHAPEIT5: phased VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    // Group the chunks of each input back together
    ligate_input = ch_phased
        .map { r -> tuple(r.group_id, r.region_size, record(vcf: r.phased_variant, index: r.index)) }
        .groupBy()
        .map { group_id, items ->
            def sorted = items.toSorted { i -> i.vcf.name }
            record(id: group_id, vcfs: sorted.collect { i -> i.vcf }.toList(), indexes: sorted.collect { i -> i.index }.toList())
        }

    ligated = SHAPEIT5_LIGATE(
        ligate_input
            .filter { r -> r.vcfs.size() > 1 }
            .map { r -> r + args + record(input_list: r.vcfs, input_list_index: r.indexes) }
    )

    ligate_index = BCFTOOLS_INDEX_LIGATE(
        ligated.map { r ->
            record(id: r.id, vcf: r.merged_variants, bcftools_index_args: args.bcftools_index_ligate_args)
        }
    )

    ch_joined = ligated.join(ligate_index, by: 'id', remainder: true)

    ch_joined.subscribe { r ->
        if (r.merged_variants == null || r.index == null) {
            error("VCF_PHASE_SHAPEIT5: ligated VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    ch_vcf_index = ligate_input
        .filter { r -> r.vcfs.size() == 1 }
        .map { r -> record(id: r.id, vcf: r.vcfs[0], index: r.indexes[0]) }
        .mix(ch_joined.map { r -> record(id: r.id, vcf: r.merged_variants, index: r.index) })

    emit:
    chunks: Channel<PhaseChunk> = ch_chunks
    vcf_index: Channel<PhaseVcf> = ch_vcf_index
}

// Zero-pads the start and end of a `chr:start-end` region to ten digits
def paddedRegion(regionbuf: String) -> String {
    def chr = regionbuf.tokenize(':')[0]
    def region = regionbuf.tokenize(':')[1]
    def start = region.tokenize('-')[0]
    def end = region.tokenize('-')[1]
    def startZeros = "0000000000${start}"
    def endZeros = "0000000000${end}"
    return "${chr}:${startZeros.substring(startZeros.length() - 10)}-${endZeros.substring(endZeros.length() - 10)}"
}

record PhaseInput {
    id: String
    vcf: Path
    index: Path
    pedigree: Path?
    reference: Path?
    reference_index: Path?
    scaffold: Path?
    scaffold_index: Path?
    region: String
    gmap: Path?
    chunks: List<String>
}

record PhaseArgs {
    glimpse2_chunk_args: String?
    shapeit5_phasecommon_args: String?
    bcftools_index_phase_args: String?
    shapeit5_ligate_args: String?
    bcftools_index_ligate_args: String?
}

record PhaseChunk {
    id: String
    regionout: String
}

record PhaseVcf {
    id: String
    vcf: Path
    index: Path
}
