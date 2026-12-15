// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run post-alignment QC tools on RNA-seq BAM files

nextflow.enable.types = true

include { DUPRADAR                                } from '../../../modules/nf-core/dupradar/main'
include { PRESEQ_LCEXTRAP                         } from '../../../modules/nf-core/preseq/lcextrap/main'
include { QUALIMAP_RNASEQ                         } from '../../../modules/nf-core/qualimap/rnaseq/main'
include { SUBREAD_FEATURECOUNTS                   } from '../../../modules/nf-core/subread/featurecounts/main'
include { CUSTOM_MULTIQCCUSTOMBIOTYPE             } from '../../../modules/nf-core/custom/multiqccustombiotype/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_QUALIMAP } from '../../../modules/nf-core/samtools/sort/main'
include { BAM_RSEQC                               } from '../bam_rseqc/main'

workflow BAM_QC_RNASEQ {
    take:
    ch_bam_bai: Channel<QcBam>
    gtf: Value<Path>
    gene_bed: Value<Path>
    fasta_fai: Value<FastaFai>
    biotypes_header: Value<Path>
    tools: List<String>             // e.g. ['preseq', 'biotype_qc', 'qualimap', 'dupradar', 'rseqc_bam_stat', 'rseqc_infer_experiment', ...]
    biotype: String                 // e.g. "gene_type" or "gene_biotype"
    args: QcRnaseqArgs

    main:
    def rseqc_modules = tools.findAll { tool -> tool.startsWith('rseqc_') }.collect { tool -> tool.replace('rseqc_', '') }.toList()

    preseq = PRESEQ_LCEXTRAP(
        ch_bam_bai.filter { _r -> 'preseq' in tools }.map { r -> r + args }
    )

    featurecounts = SUBREAD_FEATURECOUNTS(
        ch_bam_bai
            .filter { _r -> 'biotype_qc' in tools && biotype != null && !biotype.isEmpty() }
            .combine(annotation: gtf)
            .map { r -> r + args + record(bams: [r.bam]) }
    )

    biotype_qc = CUSTOM_MULTIQCCUSTOMBIOTYPE(
        featurecounts
            .combine(header: biotypes_header)
            .map { r -> r + args + record(count: r.counts) }
    )

    def sort_args = record(samtools_sort_args: args.samtools_sort_qualimap_args)

    // Requires '-n' in samtools_sort_qualimap_args to be set by the caller
    qualimap_sorted = SAMTOOLS_SORT_QUALIMAP(
        ch_bam_bai
            .filter { _r -> 'qualimap' in tools }
            .combine(fasta_fai)
            .map { r, ref -> r + ref + sort_args + record(bam: [r.bam]) }
    )

    qualimap = QUALIMAP_RNASEQ(
        qualimap_sorted
            .filter { r -> r.bam != null }
            .join(ch_bam_bai.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
            .combine(gtf: gtf)
            .map { r -> r + args }
    )

    dupradar = DUPRADAR(
        ch_bam_bai.filter { _r -> 'dupradar' in tools }.combine(gtf: gtf).map { r -> r + args }
    )

    rseqc = BAM_RSEQC(
        ch_bam_bai.filter { _r -> rseqc_modules.size() > 0 },
        gene_bed,
        rseqc_modules,
        args,
    )

    emit:
    preseq: Channel<PreseqResult> = preseq

    featurecounts: Channel<FeaturecountsResult> = featurecounts
    biotype_counts: Channel<BiotypeResult> = biotype_qc

    qualimap: Channel<QualimapResult> = qualimap

    dupradar: Channel<DupradarResult> = dupradar.map { r ->
        record(
            id: r.id,
            scatter2d: r.scatter2d,
            boxplot: r.boxplot,
            hist: r.hist,
            dupmatrix: r.dupmatrix,
            intercept_slope: r.intercept_slope,
            multiqc: r.multiqc,
        )
    }

    bamstat            = rseqc.bamstat
    innerdistance      = rseqc.innerdistance
    inferexperiment    = rseqc.inferexperiment
    junctionannotation = rseqc.junctionannotation
    junctionsaturation = rseqc.junctionsaturation
    readdistribution   = rseqc.readdistribution
    readduplication    = rseqc.readduplication
    tin                = rseqc.tin
}

record QcBam {
    id: String
    single_end: Boolean
    strandedness: String
    bam: Path
    bai: Path
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record QcRnaseqArgs {
    preseq_lcextrap_args: String?
    subread_featurecounts_args: String?
    custom_multiqccustombiotype_args: String?
    samtools_sort_qualimap_args: String?
    qualimap_rnaseq_args: String?
    dupradar_args: String?
    rseqc_bamstat_args: String?
    rseqc_innerdistance_args: String?
    rseqc_inferexperiment_args: String?
    rseqc_junctionannotation_args: String?
    rseqc_junctionsaturation_args: String?
    rseqc_readdistribution_args: String?
    rseqc_readduplication_args: String?
    rseqc_tin_args: String?
}

record PreseqResult {
    id: String
    lc_extrap: Path
    log: Path
}

record FeaturecountsResult {
    id: String
    counts: Path
    summary: Path
}

record BiotypeResult {
    id: String
    tsv: Path
    rrna: Path
}

record QualimapResult {
    id: String
    results: Path
}

record DupradarResult {
    id: String
    scatter2d: Path
    boxplot: Path
    hist: Path
    dupmatrix: Path
    intercept_slope: Path
    multiqc: Set<Path>
}
