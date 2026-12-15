// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { OPT_FLIP  } from '../../../modules/nf-core/opt/flip/main'
include { OPT_TRACK } from '../../../modules/nf-core/opt/track/main'
include { OPT_STAT  } from '../../../modules/nf-core/opt/stat/main'

workflow OPT_FLIP_TRACK_STAT {
    take:
    ch_probe_fasta: Channel<ProbeFasta>
    references: Value<References>
    gene_synonyms: Path?
    args: OptArgs

    main:

    // correct probes that are aligning to opposite strand with `flip`
    ch_flip = OPT_FLIP(
        ch_probe_fasta.combine(references).map { r, ref -> r + ref + args }
    )

    // align query probe sequences to target transcriptome
    ch_track = OPT_TRACK(
        ch_flip.combine(references).map { r, ref -> r + ref + args }
    )

    // summarizes opt binding predictions
    ch_stat = OPT_STAT(
        ch_track.join(ch_flip, by: 'id').map { r ->
            r + args + record(
                probe_targets: r.probes2target,
                fwd_oriented_probes: r.fwd_oriented_fa,
                gene_synonyms: gene_synonyms,
            )
        }
    )

    emit:
    summary: Channel<Summary> = ch_stat
}

record ProbeFasta {
    id: String
    probes_fasta: Path
}

record References {
    ref_annot_gff: Path
    ref_annot_fa: Path
}

record OptArgs {
    opt_flip_args: String?
    opt_track_args: String?
    opt_stat_args: String?
}

record Summary {
    id: String
    summary: Path
}
