// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { FASTQC       } from '../../../modules/nf-core/fastqc/main'
include { SEQFU_CHECK  } from '../../../modules/nf-core/seqfu/check/main'
include { SEQFU_STATS  } from '../../../modules/nf-core/seqfu/stats/main'
include { SEQKIT_STATS } from '../../../modules/nf-core/seqkit/stats/main'
include { SEQTK_COMP   } from '../../../modules/nf-core/seqtk/comp/main'

workflow FASTQ_QC_STATS {
    take:
    ch_reads: Channel<ReadsSample>
    skip_fastqc: Boolean
    skip_seqfu_check: Boolean
    skip_seqfu_stats: Boolean
    skip_seqkit_stats: Boolean
    skip_seqtk_comp: Boolean
    args: FastqQcStatsArgs

    main:
    ch_samples = ch_reads.map { r -> record(id: r.id) }

    // Each tool ignores the fields it doesn't declare
    ch_input = ch_reads.map { r -> r + args + record(files: r.reads, fastx: r.reads) }

    if (!skip_fastqc) {
        ch_fastqc = FASTQC(ch_input).map { r ->
            record(id: r.id, fastqc_html: r.html, fastqc_zip: r.zip)
        }
    }
    else {
        ch_fastqc = ch_samples.map { r -> record(id: r.id, fastqc_html: null, fastqc_zip: null) }
    }

    if (!skip_seqfu_check) {
        ch_seqfu_check = SEQFU_CHECK(ch_input).map { r -> record(id: r.id, seqfu_check: r.check) }
    }
    else {
        ch_seqfu_check = ch_samples.map { r -> record(id: r.id, seqfu_check: null) }
    }

    if (!skip_seqfu_stats) {
        ch_seqfu_stats = SEQFU_STATS(ch_input).map { r ->
            record(id: r.id, seqfu_stats: r.stats, seqfu_multiqc: r.multiqc)
        }
    }
    else {
        ch_seqfu_stats = ch_samples.map { r -> record(id: r.id, seqfu_stats: null, seqfu_multiqc: null) }
    }

    if (!skip_seqkit_stats) {
        ch_seqkit_stats = SEQKIT_STATS(ch_input).map { r ->
            record(id: r.id, seqkit_stats: r.stats)
        }
    }
    else {
        ch_seqkit_stats = ch_samples.map { r -> record(id: r.id, seqkit_stats: null) }
    }

    if (!skip_seqtk_comp) {
        ch_seqtk_comp = SEQTK_COMP(ch_input)
    }
    else {
        ch_seqtk_comp = ch_samples.map { r -> record(id: r.id, seqtk_stats: null) }
    }

    emit:
    samples: Channel<QcStats> = ch_samples
        .join(ch_fastqc, by: 'id')
        .join(ch_seqfu_check, by: 'id')
        .join(ch_seqfu_stats, by: 'id')
        .join(ch_seqkit_stats, by: 'id')
        .join(ch_seqtk_comp, by: 'id')
}

record ReadsSample {
    id: String
    reads: List<Path>
}

record FastqQcStatsArgs {
    fastqc_args: String?
    seqfu_check_args: String?
    seqfu_stats_args: String?
    seqkit_stats_args: String?
    seqtk_comp_args: String?
}

record QcStats {
    id: String
    fastqc_html: Set<Path>?
    fastqc_zip: Set<Path>?
    seqfu_check: Path?
    seqfu_stats: Path?
    seqfu_multiqc: Path?
    seqkit_stats: Path?
    seqtk_stats: Path?
}
