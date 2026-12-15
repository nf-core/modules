// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { QUILT_QUILT2    } from '../../../modules/nf-core/quilt/quilt2/main'
include { GLIMPSE2_LIGATE } from '../../../modules/nf-core/glimpse2/ligate/main'
include { BCFTOOLS_INDEX  } from '../../../modules/nf-core/bcftools/index/main'

workflow BAM_IMPUTE_QUILT2 {
    take:
    ch_input: Channel<QuiltSample>
    ch_reference_panel: Channel<QuiltPanel>
    ch_chunks: Channel<QuiltChunk>
    ch_map: Channel<QuiltMap>
    fasta: Value<QuiltFasta>
    n_gen: Integer
    buffer: Integer?
    args: QuiltArgs

    main:

    // Panels, maps and chunks are matched on `id`; every chunk carries its panel's chunk count
    ch_chunk_counts = ch_chunks
        .map { c -> tuple(c.id, c) }
        .groupBy()
        .map { id, items -> record(id: id, region_size: items.size()) }

    ch_parameters = ch_reference_panel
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
            r + p + args + record(
                id: "${r.id}_${p.chr}_${region_padded.replace(':', '-')}",
                group_id: "${r.id}_${p.chr}",
                sample_id: r.id,
                group_chr: p.chr,
                reference_vcf_file: p.reference_vcf,
                reference_vcf_index: p.reference_index,
                chr: p.chunk_chr,
                regions_start: p.start,
                regions_end: p.end,
                ngen: n_gen,
                buffer: buffer,
                fasta: ref.fasta,
                fasta_fai: ref.fai,
                output_prefix: "${r.id}_${region_padded.replace(':', '-')}.quilt2",
            )
        }

    ch_quilt = QUILT_QUILT2(ch_bam_params).join(ch_bam_params, by: 'id')

    ligate_input = ch_quilt
        .map { r -> tuple(r.group_id, r.region_size, record(sample_id: r.sample_id, group_chr: r.group_chr, vcf: r.vcf, tbi: r.tbi)) }
        .groupBy()
        .map { group_id, items ->
            def sorted = items.toSorted { i -> i.vcf.name }
            record(id: group_id, sample_id: sorted[0].sample_id, group_chr: sorted[0].group_chr, vcfs: sorted.collect { i -> i.vcf }.toList(), tbis: sorted.collect { i -> i.tbi }.toList())
        }

    ligated = GLIMPSE2_LIGATE(
        ligate_input.filter { r -> r.vcfs.size() > 1 }.map { r ->
            r + args + record(
                input_list: r.vcfs,
                input_index: r.tbis,
                output_prefix: "${r.sample_id}_${r.group_chr}.ligate",
            )
        }
    ).join(ligate_input, by: 'id')

    ch_indexed = BCFTOOLS_INDEX(
        ligated.map { r -> r + args + record(vcf: r.merged_variants) }
    )

    ch_joined = ligated.join(ch_indexed, by: 'id', remainder: true)

    ch_joined.subscribe { r ->
        if (r.merged_variants == null || r.index == null) {
            error("ERROR: ligated VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    ch_vcf_index = ch_joined
        .map { r -> record(id: r.sample_id, chr: r.group_chr, vcf: r.merged_variants, index: r.index) }
        .mix(
            ligate_input.filter { r -> r.vcfs.size() == 1 }.map { r ->
                record(id: r.sample_id, chr: r.group_chr, vcf: r.vcfs[0], index: r.tbis[0])
            }
        )

    emit:
    vcf_index: Channel<QuiltVcf> = ch_vcf_index
}

record QuiltSample {
    id: String
    bams: List<Path>
    bais: List<Path>
    bamlist: Path?
    samplename: Path?
}

record QuiltPanel {
    id: String
    chr: String
    reference_vcf: Path
    reference_index: Path
}

record QuiltChunk {
    id: String
    chr: String
    start: Integer?
    end: Integer?
}

record QuiltMap {
    id: String
    genetic_map: Path?
}

record QuiltFasta {
    fasta: Path?
    fai: Path?
}

record QuiltArgs {
    quilt_quilt2_args: String?
    glimpse2_ligate_args: String?
    bcftools_index_args: String?
}

record QuiltVcf {
    id: String
    chr: String
    vcf: Path
    index: Path
}
