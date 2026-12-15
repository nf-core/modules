// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { SEQFU_STATS as SEQFU_STATS_AFTER  } from '../../../modules/nf-core/seqfu/stats/main'
include { SEQFU_STATS as SEQFU_STATS_BEFORE } from '../../../modules/nf-core/seqfu/stats/main'
include { SEQKIT_REPLACE                    } from '../../../modules/nf-core/seqkit/replace/main'
include { SEQKIT_RMDUP                      } from '../../../modules/nf-core/seqkit/rmdup/main'
include { SEQKIT_SEQ                        } from '../../../modules/nf-core/seqkit/seq/main'

workflow FAA_SEQFU_SEQKIT {
    take:
    ch_fasta: Channel<Fasta>
    skip_preprocessing: Boolean
    args: SeqfuSeqkitArgs

    main:
    ch_stats_before = SEQFU_STATS_BEFORE(
        ch_fasta.map { r ->
            record(id: r.id, files: [r.fasta], seqfu_stats_args: args.seqfu_stats_before_args, output_prefix: "${r.id}_before")
        }
    )
    ch_before = ch_stats_before.map { r -> record(id: r.id, multiqc_before: r.multiqc) }

    // Preprocessing steps get distinct output prefixes so outputs do not collide with their staged inputs
    if (skip_preprocessing) {
        ch_result = ch_fasta
            .join(ch_before, by: 'id')
            .map { r -> record(id: r.id, fasta: r.fasta, multiqc_before: r.multiqc_before, multiqc_after: null) }
    }
    else {
        ch_seq = SEQKIT_SEQ(
            ch_fasta.map { r -> r + args + record(fastx: r.fasta, output_prefix: "${r.id}_seq") }
        )

        ch_replace = SEQKIT_REPLACE(
            ch_seq.map { r ->
                r + args + record(out_ext: 'fasta', output_prefix: "${r.id}_replaced")
            }
        )

        ch_rmdup = SEQKIT_RMDUP(
            ch_replace.map { r -> r + args + record(output_prefix: "${r.id}_rmdup") }
        )

        ch_stats_after = SEQFU_STATS_AFTER(
            ch_rmdup.map { r ->
                record(id: r.id, files: [r.fastx], seqfu_stats_args: args.seqfu_stats_after_args, output_prefix: "${r.id}_after")
            }
        )

        ch_result = ch_rmdup
            .join(ch_before, by: 'id')
            .join(ch_stats_after.map { r -> record(id: r.id, multiqc_after: r.multiqc) }, by: 'id')
            .map { r -> record(id: r.id, fasta: r.fastx, multiqc_before: r.multiqc_before, multiqc_after: r.multiqc_after) }
    }

    emit:
    fasta: Channel<FastaStats> = ch_result
}

record Fasta {
    id: String
    fasta: Path
}

record SeqfuSeqkitArgs {
    seqfu_stats_before_args: String?
    seqkit_seq_args: String?
    gzip_args: String?
    seqkit_replace_args: String?
    seqkit_rmdup_args: String?
    seqfu_stats_after_args: String?
}

record FastaStats {
    id: String
    fasta: Path
    multiqc_before: Path
    multiqc_after: Path?
}
