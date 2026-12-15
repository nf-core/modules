// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { SAMTOOLS_COVERAGE } from '../../../modules/nf-core/samtools/coverage/main'
include { SAMTOOLS_VIEW     } from '../../../modules/nf-core/samtools/view/main'

workflow BAM_SUBSAMPLEDEPTH_SAMTOOLS {
    take:
    ch_bam_bai: Channel<SubsampleSample>
    ch_depth: Channel<TargetDepth>
    fasta: Value<FastaFai>
    regions: Path?
    args: SubsampleDepthArgs

    main:

    // BED rows become samtools regions; without a BED, one whole-genome pass ('all' placeholder)
    region_list = regions
        ? regions.text.readLines().findAll { l -> l.trim() }.collect { l -> "${l.tokenize('\t')[0]}:${l.tokenize('\t')[1]}-${l.tokenize('\t')[2]}" }.toList()
        : ['all']

    ch_coverage_in = ch_bam_bai
        .combine(fasta)
        .flatMap { r, ref ->
            region_list.collect { region ->
                ref + record(
                    id: "${r.id}_${region.replace(':', '_')}",
                    sample_id: r.id,
                    input: r.bam,
                    input_index: r.bai,
                    samtools_coverage_args: region != 'all' ? "--region ${region} ${args.samtools_coverage_args ?: ''}" : args.samtools_coverage_args,
                )
            }
        }

    ch_coverage = SAMTOOLS_COVERAGE(ch_coverage_in).join(ch_coverage_in, by: 'id')

    // Compute downsampling factor: mean of all rows with meandepth > 0, pooled over regions
    ch_mean_depth = ch_coverage
        .map { r ->
            def rows = r.coverage.text.readLines().tail().collect { l -> l.tokenize('\t')[6].toFloat() }.findAll { d -> d > 0 }
            tuple(r.sample_id, region_list.size(), record(total: rows.sum { d -> d } as Float, n: rows.size()))
        }
        .groupBy()
        .map { sample_id, depths ->
            def n = depths.sum { d -> d.n }
            record(id: sample_id, mean_depth: n > 0 ? depths.sum { d -> d.total } / n : 0.0)
        }
        .filter { r -> r.mean_depth > 0 }

    ch_input_subsample = ch_bam_bai
        .join(ch_mean_depth, by: 'id')
        .combine(ch_depth)
        .map { r, d ->
            def fraction = d.depth / r.mean_depth
            if (fraction >= 1) {
                error("Sample ${r.id} has mean depth of ${r.mean_depth} and requested depth of ${d.depth}, resulting in a subsampling fraction of ${fraction}. As this is >= 1, no subsampling can be performed for this sample.")
            }
            r + record(
                id: "${r.id}_${d.id}",
                sample_id: r.id,
                depth_id: d.id,
                depth: d.depth,
                subsample_fraction: fraction,
            )
        }

    ch_view = SAMTOOLS_VIEW(
        ch_input_subsample.combine(fasta).map { r, ref ->
            r + ref + record(
                input: r.bam,
                index: r.bai,
                bed: regions,
                samtools_view_args: "--write-index --subsample ${r.subsample_fraction} ${args.samtools_view_args ?: ''}",
                output_prefix: "${r.id}_subsampled",
            )
        }
    )

    // Aggregate bam and index
    ch_bam_subsampled = ch_input_subsample
        .join(ch_view.map { v -> record(id: v.id, bam_out: v.bam ?: v.cram ?: v.sam, index: v.bai ?: v.csi ?: v.crai) }, by: 'id')
        .map { r ->
            record(
                id: r.id,
                sample_id: r.sample_id,
                depth_id: r.depth_id,
                depth: r.depth,
                mean_depth: r.mean_depth,
                subsample_fraction: r.subsample_fraction,
                bam: r.bam_out,
                index: r.index,
            )
        }

    emit:
    bam_subsampled: Channel<SubsampledBam> = ch_bam_subsampled
}

record SubsampleSample {
    id: String
    bam: Path
    bai: Path
}

record TargetDepth {
    id: String
    depth: Float
}

record FastaFai {
    fasta: Path
    fai: Path
}

record SubsampleDepthArgs {
    samtools_coverage_args: String?
    samtools_view_args: String?
}

record SubsampledBam {
    id: String
    sample_id: String
    depth_id: String
    depth: Float
    mean_depth: Float
    subsample_fraction: Float
    bam: Path
    index: Path?
}
