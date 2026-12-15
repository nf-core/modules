// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BUSCO_BUSCO as BUSCO_ASSEMBLY   } from '../../../modules/nf-core/busco/busco/main'
include { BUSCO_PLOT as PLOT_ASSEMBLY     } from '../../../modules/nf-core/busco/plot/main'
include { GFFREAD as EXTRACT_PROTEINS     } from '../../../modules/nf-core/gffread/main'
include { BUSCO_BUSCO as BUSCO_ANNOTATION } from '../../../modules/nf-core/busco/busco/main'
include { BUSCO_PLOT as PLOT_ANNOTATION   } from '../../../modules/nf-core/busco/plot/main'

workflow FASTA_GXF_BUSCO_PLOT {
    take:
    ch_fasta: Channel<FastaSample>
    ch_gxf: Channel<GxfSample>
    mode: String
    lineages: List<String>
    busco_lineages_path: Path?
    busco_config: Path?
    busco_cleanup: Boolean
    args: BuscoPlotArgs

    main:
    busco_opts = record(
        busco_lineages_path: busco_lineages_path,
        config_file: busco_config,
        clean_intermediates: busco_cleanup,
    )

    ch_busco_assembly_inputs = ch_fasta.flatMap { r ->
        lineages.collect { lineage ->
            record(id: "${r.id}_${lineage}", sample: r.id, mode: mode, lineage: lineage, fasta: r.fasta)
        }
    }

    ch_assembly_busco = BUSCO_ASSEMBLY(
        ch_busco_assembly_inputs.map { r ->
            r + busco_opts + record(
                fasta: [r.fasta].toSet(),
                busco_busco_args: args.busco_busco_assembly_args,
                output_prefix: "${r.sample}-${r.lineage}",
            )
        }
    )

    ch_assembly_results = ch_assembly_busco.join(ch_busco_assembly_inputs, by: 'id')

    ch_assembly_plot_summary = ASSEMBLY_PLOT_SUMMARY(
        ch_assembly_results.flatMap { r ->
            r.short_summaries_json.collect { json ->
                record(id: r.id, name: "short_summary.specific.${r.lineage}.${r.sample}_${r.lineage}.json", json: json)
            }
        }
    )

    ch_assembly_plot_inputs = ch_assembly_plot_summary
        .collect()
        .flatMap { summaries ->
            summaries.size() > 0
                ? [record(id: 'assembly', short_summary_json: summaries.collect { s -> s.summary }.toSet())]
                : []
        }

    ch_assembly_png = PLOT_ASSEMBLY(
        ch_assembly_plot_inputs.map { r ->
            r + record(busco_plot_args: args.busco_plot_assembly_args)
        }
    )

    // Only genome assemblies have annotations to evaluate; the annotation is joined to its fasta by id
    ch_gffread_inputs = ch_fasta
        .filter { _r -> mode in ['geno', 'genome'] }
        .join(ch_gxf, by: 'id')

    ch_proteins = EXTRACT_PROTEINS(
        ch_gffread_inputs.map { r -> r + args + record(gff: r.gxf) }
    ).map { r ->
        if (r.gffread_fasta == null) {
            error("EXTRACT_PROTEINS produced no FASTA for '${r.id}': gffread_args must include -y, -x or -w")
        }
        record(id: r.id, fasta: r.gffread_fasta)
    }

    ch_busco_annotation_inputs = ch_proteins.flatMap { r ->
        lineages.collect { lineage ->
            record(id: "${r.id}_${lineage}", sample: r.id, mode: 'proteins', lineage: lineage, fasta: r.fasta)
        }
    }

    ch_annotation_busco = BUSCO_ANNOTATION(
        ch_busco_annotation_inputs.map { r ->
            r + busco_opts + record(
                fasta: [r.fasta].toSet(),
                busco_busco_args: args.busco_busco_annotation_args,
                output_prefix: "${r.sample}-${r.lineage}",
            )
        }
    )

    ch_annotation_results = ch_annotation_busco.join(ch_busco_annotation_inputs, by: 'id')

    ch_annotation_plot_summary = ANNOTATION_PLOT_SUMMARY(
        ch_annotation_results.flatMap { r ->
            r.short_summaries_json.collect { json ->
                record(id: r.id, name: "short_summary.specific.${r.lineage}.${r.sample}_${r.lineage}.proteins.json", json: json)
            }
        }
    )

    ch_annotation_plot_inputs = ch_annotation_plot_summary
        .collect()
        .flatMap { summaries ->
            summaries.size() > 0
                ? [record(id: 'annotation', short_summary_json: summaries.collect { s -> s.summary }.toSet())]
                : []
        }

    ch_annotation_png = PLOT_ANNOTATION(
        ch_annotation_plot_inputs.map { r ->
            r + record(busco_plot_args: args.busco_plot_annotation_args)
        }
    )

    emit:
    // Per-sample/lineage results and the cohort-wide plots differ in cardinality, so they stay separate emits
    assembly: Channel<BuscoResult> = ch_assembly_results.map { r -> buscoResult(r) }
    assembly_plot: Channel<BuscoPlot> = ch_assembly_plot_inputs.join(ch_assembly_png, by: 'id')
    annotation: Channel<BuscoResult> = ch_annotation_results.map { r -> buscoResult(r) }
    annotation_plot: Channel<BuscoPlot> = ch_annotation_plot_inputs.join(ch_annotation_png, by: 'id')
}

def buscoResult(r: BuscoResult) -> BuscoResult {
    return record(
        id: r.id,
        sample: r.sample,
        mode: r.mode,
        lineage: r.lineage,
        batch_summary: r.batch_summary,
        short_summaries_txt: r.short_summaries_txt,
        short_summaries_json: r.short_summaries_json,
        full_table: r.full_table,
    )
}

// Write one BUSCO assembly summary under the name the plot step expects
process ASSEMBLY_PLOT_SUMMARY {
    input:
    record(
        id: String,
        name: String,
        json: Path
    )

    output:
    record(
        id: id,
        summary: file(name),
    )

    script:
    """
    cat ${json} > ${name}
    """

    stub:
    """
    touch ${name}
    """
}

// Write one BUSCO annotation summary under the name the plot step expects
process ANNOTATION_PLOT_SUMMARY {
    input:
    record(
        id: String,
        name: String,
        json: Path
    )

    output:
    record(
        id: id,
        summary: file(name),
    )

    script:
    """
    cat ${json} > ${name}
    """

    stub:
    """
    touch ${name}
    """
}

record FastaSample {
    id: String
    fasta: Path
}

record GxfSample {
    id: String
    gxf: Path
}

record BuscoPlotArgs {
    busco_busco_assembly_args: String?
    busco_plot_assembly_args: String?
    gffread_args: String?
    busco_busco_annotation_args: String?
    busco_plot_annotation_args: String?
}

record BuscoResult {
    id: String
    sample: String
    mode: String
    lineage: String
    batch_summary: Path
    short_summaries_txt: Set<Path>
    short_summaries_json: Set<Path>
    full_table: Set<Path>
}

record BuscoPlot {
    id: String
    short_summary_json: Set<Path>
    png: Set<Path>
}
