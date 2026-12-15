// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { HMMER_HMMBUILD                            } from '../../../modules/nf-core/hmmer/hmmbuild/main'
include { HMMER_HMMALIGN as HMMER_HMMALIGNREF       } from '../../../modules/nf-core/hmmer/hmmalign/main'
include { HMMER_HMMALIGN as HMMER_HMMALIGNQUERY     } from '../../../modules/nf-core/hmmer/hmmalign/main'
include { HMMER_ESLALIMASK as HMMER_MASKREF         } from '../../../modules/nf-core/hmmer/eslalimask/main'
include { HMMER_ESLALIMASK as HMMER_MASKQUERY       } from '../../../modules/nf-core/hmmer/eslalimask/main'
include { HMMER_ESLREFORMAT as HMMER_UNALIGNREF     } from '../../../modules/nf-core/hmmer/eslreformat/main'
include { HMMER_ESLREFORMAT as HMMER_AFAFORMATREF   } from '../../../modules/nf-core/hmmer/eslreformat/main'
include { HMMER_ESLREFORMAT as HMMER_AFAFORMATQUERY } from '../../../modules/nf-core/hmmer/eslreformat/main'
include { CLUSTALO_ALIGN                            } from '../../../modules/nf-core/clustalo/align/main'
include { MAFFT_ALIGN                               } from '../../../modules/nf-core/mafft/align/main'
include { EPANG_FILTERQUERY                         } from '../../../modules/nf-core/epang/filterquery/main'
include { EPANG_PLACE                               } from '../../../modules/nf-core/epang/place/main'
include { EPANG_SPLIT as EPANG_SPLIT_CLUSTALO       } from '../../../modules/nf-core/epang/split/main'
include { EPANG_SPLIT as EPANG_SPLIT_MAFFT          } from '../../../modules/nf-core/epang/split/main'
include { GAPPA_EXAMINEGRAFT as GAPPA_GRAFT         } from '../../../modules/nf-core/gappa/examinegraft/main'
include { GAPPA_EXAMINEASSIGN as GAPPA_ASSIGN       } from '../../../modules/nf-core/gappa/examineassign/main'
include { GAPPA_EXAMINEHEATTREE as GAPPA_HEATTREE   } from '../../../modules/nf-core/gappa/examineheattree/main'

workflow FASTA_NEWICK_EPANG_GAPPA {
    take:
    ch_pp_data: Channel<PlacementData>
    compress_alignment: Boolean        // write the clustalo and mafft alignments gzipped
    args: PlacementArgs

    main:
    // Divide the input channel into three: One each for hmmer, clustalo and mafft alignment
    ch_hmmer_data = ch_pp_data.filter { r -> r.alignmethod == 'hmmer' }
    ch_clustalo_data = ch_pp_data.filter { r -> r.alignmethod == 'clustalo' }
    ch_mafft_data = ch_pp_data.filter { r -> r.alignmethod == 'mafft' }
    ch_hmm_build = ch_hmmer_data.filter { r -> r.hmmfile == null }
    ch_hmm_given = ch_hmmer_data.filter { r -> r.hmmfile != null }

    // 1.a.1 HMMER alignment: For entries that do not specify an hmm file, build one to use for alignment
    hmmbuild = HMMER_HMMBUILD(
        ch_hmm_build.map { r -> r + args + record(alignment: r.refseqfile) }
    )

    // 1.a.2 This handles mixed input where some samples have hmmfile set, while others don't (sample sheet input)
    ch_hmm = hmmbuild
        .map { r -> record(id: r.id, hmm: r.hmm) }
        .mix(ch_hmm_given.map { r -> record(id: r.id, hmm: r.hmmfile) })

    // Unalign the reference sequences so they can be aligned to the hmm
    unaligned = HMMER_UNALIGNREF(
        ch_hmm_build.map { r ->
            r + record(
                seqfile: r.refseqfile,
                postprocessing_script: '| sed "/^>/!s/-//g"',
                hmmer_eslreformat_args: args.hmmer_unalignref_args,
            )
        }
    )

    ch_hmmer_unaligned = unaligned
        .map { r -> record(id: r.id, fasta: r.seqreformated) }
        .mix(ch_hmm_given.map { r -> record(id: r.id, fasta: r.refseqfile) })

    alignref = HMMER_HMMALIGNREF(
        ch_hmmer_unaligned
            .join(ch_hmm, by: 'id')
            .map { r -> r + record(hmmer_hmmalign_args: args.hmmer_hmmalignref_args) }
    )

    alignquery = HMMER_HMMALIGNQUERY(
        ch_hmmer_data
            .join(ch_hmm, by: 'id')
            .map { r ->
                r + record(
                    fasta: r.queryseqfile,
                    hmmer_hmmalign_args: args.hmmer_hmmalignquery_args,
                )
            }
    )

    no_mask_outputs = record(
        fmask_rf: false,
        fmask_all: false,
        gmask_rf: false,
        gmask_all: false,
        pmask_rf: false,
        pmask_all: false,
    )

    maskref = HMMER_MASKREF(
        alignref.map { r ->
            r + no_mask_outputs + record(
                unmaskedaln: r.sto,
                hmmer_eslalimask_args: args.hmmer_maskref_args,
            )
        }
    )

    maskquery = HMMER_MASKQUERY(
        alignquery.map { r ->
            r + no_mask_outputs + record(
                unmaskedaln: r.sto,
                hmmer_eslalimask_args: args.hmmer_maskquery_args,
            )
        }
    )

    afaref = HMMER_AFAFORMATREF(
        maskref.map { r ->
            record(id: r.id, seqfile: r.maskedaln, postprocessing_script: '', hmmer_eslreformat_args: args.hmmer_afaformatref_args)
        }
    )
    afaquery = HMMER_AFAFORMATQUERY(
        maskquery.map { r ->
            record(id: r.id, seqfile: r.maskedaln, postprocessing_script: '', hmmer_eslreformat_args: args.hmmer_afaformatquery_args)
        }
    )

    clustalo = CLUSTALO_ALIGN(
        ch_clustalo_data.map { r ->
            r + args + record(
                fasta: r.queryseqfile,
                profile1: r.refseqfile,
                compress: compress_alignment,
            )
        }
    )

    split_clustalo = EPANG_SPLIT_CLUSTALO(
        ch_clustalo_data
            .map { r -> record(id: r.id, refaln: r.refseqfile) }
            .join(clustalo.map { r -> record(id: r.id, fullaln: r.alignment) }, by: 'id')
            .map { r -> r + record(epang_split_args: args.epang_split_clustalo_args) }
    )

    mafft = MAFFT_ALIGN(
        ch_mafft_data.map { r ->
            r + args + record(
                fasta: r.refseqfile,
                add: r.queryseqfile,
                compress: compress_alignment,
            )
        }
    )

    split_mafft = EPANG_SPLIT_MAFFT(
        ch_mafft_data
            .map { r -> record(id: r.id, refaln: r.refseqfile) }
            .join(mafft.map { r -> record(id: r.id, fullaln: r.fas) }, by: 'id')
            .map { r -> r + record(epang_split_args: args.epang_split_mafft_args) }
    )

    ch_epang_hmmer = ch_hmmer_data
        .join(afaquery.map { r -> record(id: r.id, query: r.seqreformated) }, by: 'id')
        .join(afaref.map { r -> record(id: r.id, reference: r.seqreformated) }, by: 'id')

    ch_epang_aligned = ch_epang_hmmer
        .mix(ch_clustalo_data.join(split_clustalo, by: 'id'))
        .mix(ch_mafft_data.join(split_mafft, by: 'id'))

    // 4.a Drop the queries EPA-ng cannot place, i.e. those with no residue in the columns the
    // reference occupies: EPA-ng aborts the whole run on such a query. The thresholds are
    // optional fields of the input, so callers that don't set them get the defaults. A sample
    // with no query left has no EPANG_FILTERQUERY query output and so no placement outputs.
    filterquery = EPANG_FILTERQUERY(
        ch_epang_aligned.map { r ->
            r + record(
                reference: [r.reference].toSet(),
                query: [r.query].toSet(),
                min_query_columns: r.min_query_columns != null ? r.min_query_columns : 1,
                min_reference_coverage: r.min_reference_coverage ?: 0.0,
            )
        }
    )

    filterquery.subscribe { r ->
        def rows = r.table.text.readLines().tail()
        def dropped = rows.findAll { row -> row.endsWith('\tfalse') }.size()
        if (rows.size() > 0 && dropped == rows.size()) {
            log.warn("EPANG_FILTERQUERY: none of the ${rows.size()} query sequences of '${r.id}' passed the filter, so nothing is placed; see ${r.table.name}")
        }
        else if (dropped > 0) {
            log.warn("EPANG_FILTERQUERY: ${dropped} of ${rows.size()} query sequences of '${r.id}' were dropped before placement because of too few residues in the occupied reference columns; see ${r.table.name}")
        }
    }

    ch_queryaln = filterquery
        .filter { r -> r.query != null }
        .map { r -> record(id: r.id, queryaln: r.query) }

    placed = EPANG_PLACE(
        ch_epang_aligned
            .join(ch_queryaln, by: 'id')
            .map { r ->
                r + record(
                    referencealn: r.reference,
                    referencetree: r.refphylogeny,
                    epang_place_args: args.epang_place_args ? "${args.epang_place_args} --model ${r.model}" : "--model ${r.model}",
                )
            }
    )

    ch_jplace = placed.filter { r -> r.jplace != null }

    graft = GAPPA_GRAFT(
        ch_jplace.map { r -> r + args }
    )

    assign = GAPPA_ASSIGN(
        ch_jplace
            .join(ch_pp_data, by: 'id')
            .map { r -> r + args }
    )

    heattree = GAPPA_HEATTREE(
        ch_jplace.map { r -> r + args }
    )

    emit:
    placements: Channel<Placement> = placed
        .join(graft, by: 'id', remainder: true)
        .join(assign, by: 'id', remainder: true)
        .join(heattree.map { r -> record(id: r.id, svg: r.svg) }, by: 'id', remainder: true)
        .map { r ->
            record(
                id: r.id,
                epang: r.epang,
                jplace: r.jplace,
                epang_log: r.log,
                grafted_phylogeny: r.newick,
                taxonomy_profile: r.profile,
                taxonomy_per_query: r.per_query,
                heattree: r.svg,
            )
        }
    filterquery_table: Channel<FilterQueryTable> = filterquery.map { r -> record(id: r.id, table: r.table) }
    hmmbuild_log: Channel<HmmbuildLog> = hmmbuild.map { r -> record(id: r.id, hmmbuildout: r.hmmbuildout) }
}

record PlacementData {
    id: String
    alignmethod: String            // hmmer, clustalo or mafft
    queryseqfile: Path
    refseqfile: Path
    refphylogeny: Path
    hmmfile: Path?                 // hmmer only; built from the reference sequences when not set
    model: String                  // phylogenetic model to use in placement, e.g. 'LG+F' or 'GTR+I+F'
    taxonomy: Path
    min_query_columns: Integer?    // default 1
    min_reference_coverage: Float? // default 0.0
}

record PlacementArgs {
    hmmer_hmmbuild_args: String?
    hmmer_unalignref_args: String?
    hmmer_hmmalignref_args: String?
    hmmer_hmmalignquery_args: String?
    hmmer_maskref_args: String?
    hmmer_maskquery_args: String?
    hmmer_afaformatref_args: String?
    hmmer_afaformatquery_args: String?
    clustalo_align_args: String?
    mafft_align_args: String?
    epang_split_clustalo_args: String?
    epang_split_mafft_args: String?
    epang_place_args: String?
    gappa_examinegraft_args: String?
    gappa_examineassign_args: String?
    gappa_examineheattree_args: String?
}

record Placement {
    id: String
    epang: Path?
    jplace: Path?
    epang_log: Path
    grafted_phylogeny: Path?
    taxonomy_profile: Path?
    taxonomy_per_query: Path?
    heattree: Path?
}

record FilterQueryTable {
    id: String
    table: Path
}

record HmmbuildLog {
    id: String
    hmmbuildout: Path
}
