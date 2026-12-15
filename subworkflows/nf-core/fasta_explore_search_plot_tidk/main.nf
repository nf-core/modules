// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { SEQKIT_SEQ as FILTER_BY_LENGTH         } from '../../../modules/nf-core/seqkit/seq/main'
include { SEQKIT_SORT as SORT_BY_LENGTH          } from '../../../modules/nf-core/seqkit/sort/main'
include { TIDK_EXPLORE                           } from '../../../modules/nf-core/tidk/explore/main'
include { TIDK_SEARCH as TIDK_SEARCH_APRIORI     } from '../../../modules/nf-core/tidk/search/main'
include { TIDK_SEARCH as TIDK_SEARCH_APOSTERIORI } from '../../../modules/nf-core/tidk/search/main'
include { TIDK_PLOT as TIDK_PLOT_APRIORI         } from '../../../modules/nf-core/tidk/plot/main'
include { TIDK_PLOT as TIDK_PLOT_APOSTERIORI     } from '../../../modules/nf-core/tidk/plot/main'

workflow FASTA_EXPLORE_SEARCH_PLOT_TIDK {
    take:
    ch_fasta: Channel<FastaSample>
    args: TidkArgs

    main:
    ch_filtered_fasta = FILTER_BY_LENGTH(
        ch_fasta.map { r ->
            r + args + record(
                fastx: r.fasta,
                gzip_args: args.seqkit_seq_gzip_args,
                output_prefix: "${r.id}.filtered",
            )
        }
    )

    ch_sorted_fasta = SORT_BY_LENGTH(
        ch_filtered_fasta.map { r ->
            r + args + record(
                gzip_args: args.seqkit_sort_gzip_args,
                output_prefix: "${r.id}.sorted",
            )
        }
    )

    ch_explore = TIDK_EXPLORE(
        ch_filtered_fasta.map { r -> r + args + record(fasta: r.fastx) }
    )

    // A priori: only samples that bring a telomere sequence
    ch_apriori_inputs = ch_sorted_fasta
        .join(ch_fasta, by: 'id')
        .filter { r -> r.apriori_sequence != null }

    ch_apriori_tsv = TIDK_SEARCH_APRIORI(
        ch_apriori_inputs.map { r ->
            record(id: r.id, fasta: r.fastx, string: r.apriori_sequence, tidk_search_args: args.tidk_search_apriori_args)
        }
    )

    ch_apriori_svg = TIDK_PLOT_APRIORI(
        ch_apriori_tsv.map { r -> r + record(tidk_plot_args: args.tidk_plot_apriori_args) }
    )

    // A posteriori: the top sequence found by TIDK_EXPLORE
    ch_aposteriori_inputs = ch_sorted_fasta
        .join(ch_explore, by: 'id')
        .filter { r -> r.top_sequence != null }

    ch_aposteriori_tsv = TIDK_SEARCH_APOSTERIORI(
        ch_aposteriori_inputs.map { r ->
            record(id: r.id, fasta: r.fastx, string: r.top_sequence.text.strip(), tidk_search_args: args.tidk_search_aposteriori_args)
        }
    )

    ch_aposteriori_svg = TIDK_PLOT_APOSTERIORI(
        ch_aposteriori_tsv.map { r -> r + record(tidk_plot_args: args.tidk_plot_aposteriori_args) }
    )

    ch_apriori = ch_apriori_tsv
        .join(ch_apriori_svg, by: 'id')
        .map { r -> record(id: r.id, tsv: r.tsv, svg: r.svg) }

    ch_aposteriori = ch_aposteriori_tsv
        .join(ch_aposteriori_svg, by: 'id')
        .join(ch_aposteriori_inputs.map { r -> record(id: r.id, sequence: r.top_sequence) }, by: 'id')
        .map { r -> record(id: r.id, sequence: r.sequence, tsv: r.tsv, svg: r.svg) }

    emit:
    apriori: Channel<AprioriResult> = ch_apriori
    aposteriori: Channel<AposterioriResult> = ch_aposteriori
}

record FastaSample {
    id: String
    fasta: Path
    apriori_sequence: String?
}

record TidkArgs {
    seqkit_seq_args: String?
    seqkit_seq_gzip_args: String?
    seqkit_sort_args: String?
    seqkit_sort_gzip_args: String?
    tidk_explore_args: String?
    tidk_search_apriori_args: String?
    tidk_search_aposteriori_args: String?
    tidk_plot_apriori_args: String?
    tidk_plot_aposteriori_args: String?
}

record AprioriResult {
    id: String
    tsv: Path
    svg: Path
}

record AposterioriResult {
    id: String
    sequence: Path
    tsv: Path
    svg: Path
}
