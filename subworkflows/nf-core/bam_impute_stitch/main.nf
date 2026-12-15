// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { STITCH                                  } from '../../../modules/nf-core/stitch/main'
include { GLIMPSE2_LIGATE                         } from '../../../modules/nf-core/glimpse2/ligate/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_PHASE  } from '../../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_LIGATE } from '../../../modules/nf-core/bcftools/index/main'

workflow BAM_IMPUTE_STITCH {
    take:
    ch_input: Channel<StitchSample>
    ch_posfile: Channel<StitchPanel>
    ch_chunks: Channel<StitchChunk>
    ch_map: Channel<StitchMap>
    fasta: Value<StitchFasta>
    k_val: Integer
    n_gen: Integer
    buffer: Integer?
    seed: Integer?
    args: StitchArgs

    main:

    // Panels, maps and chunks are matched on `id`; every chunk carries its panel's chunk count
    ch_chunk_counts = ch_chunks
        .map { c -> tuple(c.id, c) }
        .groupBy()
        .map { id, items -> record(id: id, region_size: items.size()) }

    ch_parameters = ch_posfile
        .join(ch_map, by: 'id')
        .join(ch_chunks.map { c -> record(id: c.id, chunk_chr: c.chr, start: c.start, end: c.end) }, by: 'id')
        .join(ch_chunk_counts, by: 'id')

    ch_parameters
        .collect()
        .subscribe { rows ->
            if (rows.isEmpty()) {
                error("ERROR: join operation resulted in an empty channel. Please provide a valid ch_chunks and ch_map channel as input.")
            }
        }

    ch_bam_params = ch_input
        .combine(fasta)
        .combine(ch_parameters)
        .map { r, ref, p ->
            def start_zeros = "0000000000${p.start}"
            def end_zeros = "0000000000${p.end}"
            def region_padded = p.start != null && p.end != null
                ? "${p.chunk_chr}:${start_zeros.substring(start_zeros.length() - 10)}-${end_zeros.substring(end_zeros.length() - 10)}"
                : p.chunk_chr
            p + args + record(
                id: "${r.id}_${p.chr}_${region_padded.replace(':', '-')}",
                group_id: "${r.id}_${p.chr}",
                sample_id: r.id,
                group_chr: p.chr,
                collected_crams: r.bams,
                collected_crais: r.bais,
                cramlist: r.bamlist,
                samplename: r.samplename,
                chromosome_name: p.chunk_chr,
                buffer: buffer,
                K: k_val,
                nGen: n_gen,
                fasta: ref.fasta,
                fasta_fai: ref.fai,
                seed: seed,
                output_prefix: "${r.id}_${region_padded.replace(':', '-')}.stitch",
            )
        }

    ch_stitch = STITCH(ch_bam_params).join(ch_bam_params, by: 'id')

    ch_phase_index = BCFTOOLS_INDEX_PHASE(
        ch_stitch.map { r -> r + record(bcftools_index_args: args.bcftools_index_phase_args) }
    )

    ch_phased = ch_stitch.join(ch_phase_index, by: 'id', remainder: true)

    ch_phased.subscribe { r ->
        if (r.vcf == null || r.index == null) {
            error("ERROR: phased VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    ligate_input = ch_phased
        .map { r -> tuple(r.group_id, r.region_size, record(sample_id: r.sample_id, group_chr: r.group_chr, vcf: r.vcf, index: r.index)) }
        .groupBy()
        .map { group_id, items ->
            def sorted = items.toSorted { i -> i.vcf.name }
            record(id: group_id, sample_id: sorted[0].sample_id, group_chr: sorted[0].group_chr, vcfs: sorted.collect { i -> i.vcf }.toList(), indexes: sorted.collect { i -> i.index }.toList())
        }

    ligated = GLIMPSE2_LIGATE(
        ligate_input.filter { r -> r.vcfs.size() > 1 }.map { r ->
            r + args + record(
                input_list: r.vcfs,
                input_index: r.indexes,
                output_prefix: "${r.sample_id}_${r.group_chr}.ligate",
            )
        }
    ).join(ligate_input, by: 'id')

    ch_ligate_index = BCFTOOLS_INDEX_LIGATE(
        ligated.map { r ->
            record(id: r.id, vcf: r.merged_variants, bcftools_index_args: args.bcftools_index_ligate_args)
        }
    )

    ch_joined = ligated.join(ch_ligate_index, by: 'id', remainder: true)

    ch_joined.subscribe { r ->
        if (r.merged_variants == null || r.index == null) {
            error("ERROR: ligated VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    ch_vcf_index = ch_joined
        .map { r -> record(id: r.sample_id, chr: r.group_chr, vcf: r.merged_variants, index: r.index) }
        .mix(
            ligate_input.filter { r -> r.vcfs.size() == 1 }.map { r ->
                record(id: r.sample_id, chr: r.group_chr, vcf: r.vcfs[0], index: r.indexes[0])
            }
        )

    emit:
    vcf_index: Channel<StitchVcf> = ch_vcf_index
}

record StitchSample {
    id: String
    bams: List<Path>
    bais: List<Path>
    bamlist: Path?
    samplename: Path?
}

record StitchPanel {
    id: String
    chr: String
    posfile: Path
}

record StitchChunk {
    id: String
    chr: String
    start: Integer?
    end: Integer?
}

record StitchMap {
    id: String
    genetic_map: Path?
}

record StitchFasta {
    fasta: Path?
    fai: Path?
}

record StitchArgs {
    stitch_args: String?
    rsync_args: String?
    bcftools_index_phase_args: String?
    glimpse2_ligate_args: String?
    bcftools_index_ligate_args: String?
}

record StitchVcf {
    id: String
    chr: String
    vcf: Path
    index: Path
}
