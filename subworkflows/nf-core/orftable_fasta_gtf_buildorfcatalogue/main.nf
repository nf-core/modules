// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Build a multi-caller Ribo-seq ORF catalogue from per-sample, per-caller
// ORF prediction tables. Composes the normaliser (run once per caller-tagged
// input), the merger (one cohort-level invocation), and bedtools/getfasta +
// seqkit/translate to produce the catalogue AA FASTA. An optional amino-acid
// clustering pass (controlled by `collapse`) folds duplicate small ORFs.

nextflow.enable.types = true

include { CUSTOM_ORFNORMALISE } from '../../../modules/nf-core/custom/orfnormalise/main'
include { CUSTOM_ORFMERGE     } from '../../../modules/nf-core/custom/orfmerge/main'
include { BEDTOOLS_GETFASTA   } from '../../../modules/nf-core/bedtools/getfasta/main'
include { SEQKIT_TRANSLATE    } from '../../../modules/nf-core/seqkit/translate/main'
include { MMSEQS_EASYCLUSTER  } from '../../../modules/nf-core/mmseqs/easycluster/main'
include { CUSTOM_ORFCOLLAPSE  } from '../../../modules/nf-core/custom/orfcollapse/main'

workflow ORFTABLE_FASTA_GTF_BUILDORFCATALOGUE {
    take:
    orf_tables: Channel<OrfTable>
    fasta: Value<Path>
    gtf: Value<Path>
    rpbp_labels: Value<Path?>
    collapse: Boolean
    args: OrfCatalogueArgs

    main:
    // Normalise each caller output once per input emission (the template dispatches on `caller`);
    // output_prefix keeps filenames unique per caller-sample because the merger stages all BED12s together
    normalised = CUSTOM_ORFNORMALISE(
        orf_tables
            .combine(gtf: gtf)
            .combine(orf_labels: rpbp_labels)
            .map { r ->
                r + args + record(orfs_table: r.orf_table, output_prefix: "${r.id}_${r.caller}")
            }
    )

    // 2. Gather all normalised BED12s + sidecar TSVs across callers and
    //    samples into a single cohort record. `collect()` on an empty
    //    upstream channel still emits `[]`, so skip that case rather than
    //    feeding the merger a zero-arity input list.
    merge_in = normalised
        .collect()
        .flatMap { items ->
            items.isEmpty() ? [] : [record(id: 'cohort', bed12s: items.collect { r -> r.bed12 }.toSet(), tsvs: items.collect { r -> r.tsv }.toSet())]
        }

    merged = CUSTOM_ORFMERGE(
        merge_in.map { r -> r + args }
    )

    // 3. Lift the merged BED12 into nucleotide then amino-acid FASTA, keyed by
    //    orf_id. `bedtools getfasta -split -s -nameOnly` walks BED12 blocks in
    //    mRNA order on the correct strand and names each sequence by the BED
    //    name (orf_id); `seqkit translate --trim` drops trailing stops.
    nucleotides = BEDTOOLS_GETFASTA(
        merged.combine(fasta: fasta).map { r -> r + args + record(bed: r.bed12) }
    )
    translated = SEQKIT_TRANSLATE(
        nucleotides.map { r -> r + args + record(fastx: r.fasta) }
    )

    // Assemble the merged catalogue (BED12 + tables + AA FASTA) on one cohort record and route by `collapse`.
    // The coordinate merge only collapses overlapping ORFs; the collapse route also clusters peptides by amino-acid identity
    // and folds small-ORF (aa_length <= 100) clusters to one representative each (GENCODE Ribo-seq ORF catalogue convention, Mudge et al. 2022).
    routed = merged.join(translated.map { r -> record(id: r.id, aa_fasta: r.fastx) }, by: 'id')

    // Consensus: ORFs meeting --min-callers / --min-samples, taken from the collapsed catalogue when collapse runs, else from the merger
    if (collapse) {
        clustered = MMSEQS_EASYCLUSTER(
            routed.map { r -> r + args + record(sequence: r.aa_fasta) }
        )

        ch_catalogue = CUSTOM_ORFCOLLAPSE(
            routed
                .join(clustered.map { r -> record(id: r.id, cluster_tsv: r.tsv) }, by: 'id')
                .map { r -> r + args }
        )
    }
    else {
        ch_catalogue = routed
    }

    catalogue = ch_catalogue.map { r ->
        record(
            id: r.id,
            catalogue_bed12: r.bed12,
            catalogue_tsv: r.catalogue_tsv,
            orf_to_gene_tsv: r.orf_to_gene_tsv,
            catalogue_aa_fasta: r.aa_fasta,
            multiqc: r.multiqc,
            consensus_bed12: r.consensus_bed12,
            consensus_tsv: r.consensus_tsv,
            consensus_orf_to_gene_tsv: r.consensus_orf_to_gene_tsv,
        )
    }

    emit:
    catalogue: Channel<OrfCatalogue> = catalogue
}

record OrfTable {
    id: String
    orf_table: Path
    caller: String
}

record OrfCatalogueArgs {
    custom_orfnormalise_args: String?
    custom_orfmerge_args: String?
    bedtools_getfasta_args: String?
    seqkit_translate_args: String?
    gzip_args: String?
    mmseqs_easycluster_args: String?
    custom_orfcollapse_args: String?
}

record OrfCatalogue {
    id: String
    catalogue_bed12: Path
    catalogue_tsv: Path
    orf_to_gene_tsv: Path
    catalogue_aa_fasta: Path
    multiqc: Path
    consensus_bed12: Path
    consensus_tsv: Path
    consensus_orf_to_gene_tsv: Path
}
