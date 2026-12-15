// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

/*
 * TAPS methylation conversion subworkflow
 *
 * Uses rastair to assess C->T conversion as a readout for methylation in a genome-wide basis.
 * By default runs rastair 0.8 (mbias -> mbiasparser -> call -> methylkit). With `use_rastair2`,
 * runs rastair version 2 instead (mbias -> call), which writes a VCF (methylation, SNVs) and a CpG BED, plus
 * bcftools stats. rastair2 mbias needs paired-end reads, so single-end samples are called without trimming.
 * With `trims`, both callers use those bases to ignore and the M-bias steps are skipped.
 * Note: rastair version 2 is free for non-commercial use only (University of Oxford licence).
 */

nextflow.enable.types = true

include { RASTAIR_MBIAS       } from '../../../modules/nf-core/rastair/mbias/main'
include { RASTAIR_MBIASPARSER } from '../../../modules/nf-core/rastair/mbiasparser/main'
include { RASTAIR_CALL        } from '../../../modules/nf-core/rastair/call/main'
include { RASTAIR_METHYLKIT   } from '../../../modules/nf-core/rastair/methylkit/main'
include { RASTAIR2_MBIAS      } from '../../../modules/nf-core/rastair2/mbias/main'
include { RASTAIR2_CALL       } from '../../../modules/nf-core/rastair2/call/main'
include { BCFTOOLS_STATS      } from '../../../modules/nf-core/bcftools/stats/main'

workflow BAM_TAPS_CONVERSION {
    take:
    ch_bam_bai: Channel<BamBai>    // BAM and BAI from alignment
    reference: Value<Reference>
    use_rastair2: Boolean          // run rastair version 2 instead of rastair 0.8
    trims: List<String>            // [ nOT, nOB ] bases to ignore, each 'r1_start,r1_end,r2_start,r2_end'; [] to use the M-bias estimate
    args: TapsArgs

    main:
    ch_rastair = channel.empty()
    ch_rastair2 = channel.empty()
    ch_rastair2_mbias = channel.empty()

    if (trims && !(trims.size() == 2 && trims.every { trim -> trim ==~ /\d+,\d+,\d+,\d+/ })) {
        error("bam_taps_conversion: trims must be [] or [ nOT, nOB ], each as 'r1_start,r1_end,r2_start,r2_end' (got ${trims})")
    }

    if (use_rastair2) {
        if (trims) {
            trims_file = TRIMS_FILE(channel.of(record(id: 'trims', trim_OT: trims[0], trim_OB: trims[1])))
            ch_call_cutoffs = ch_bam_bai
                .combine(trims_file)
                .map { r, t -> record(id: r.id, cutoffs: [t.cutoffs]) }
        }
        else {
            mbias2 = RASTAIR2_MBIAS(
                ch_bam_bai
                    .filter { r -> !r.single_end }
                    .combine(reference)
                    .map { r, ref -> r + ref + args + record(index: r.bai) }
            )

            // Without --region, mbias writes cutoffs for every contig with enough data: use the longest contig
            ch_mbias_cutoffs = mbias2
                .combine(reference)
                .map { r, ref ->
                    def files = r.cutoffs.toSorted { f -> f.name }
                    def contigs = ref.fai.text
                        .readLines()
                        .collect { line ->
                            def fields = line.tokenize('\t')
                            record(name: fields[0], length: fields[1].toLong())
                        }
                    def longest = files.max { cutoffs_file ->
                        def matching = contigs.findAll { c -> cutoffs_file.name.endsWith(".${c.name}.cutoffs.txt") }
                        matching ? matching.max { c -> c.name.length() }.length : 0L
                    }
                    record(id: r.id, html: r.html, cutoffs: longest)
                }
            ch_rastair2_mbias = ch_mbias_cutoffs
            ch_call_cutoffs = ch_mbias_cutoffs.map { r -> record(id: r.id, cutoffs: [r.cutoffs]) }
        }

        called2 = RASTAIR2_CALL(
            ch_bam_bai
                .join(ch_call_cutoffs, by: 'id', remainder: true)
                .combine(reference)
                .map { r, ref -> r + ref + args + record(index: r.bai, mbias_cutoffs: r.cutoffs) }
        )

        stats = BCFTOOLS_STATS(
            called2.map { r -> r + args }
        )

        ch_rastair2 = called2.join(stats, by: 'id')
    }
    else {
        if (trims) {
            ch_trims = ch_bam_bai.map { r -> record(id: r.id, mbias: null, trim_OT: trims[0], trim_OB: trims[1]) }
        }
        else {
            mbias = RASTAIR_MBIAS(
                ch_bam_bai.combine(reference).map { r, ref -> r + ref + args }
            )

            parsed = RASTAIR_MBIASPARSER(
                mbias.map { r -> r + record(rastair_mbias_txt: r.txt) }
            )

            ch_trims = mbias
                .map { r -> record(id: r.id, mbias: r.txt) }
                .join(parsed.map { r -> record(id: r.id, trim_OT: r.mbias_processed_str[0], trim_OB: r.mbias_processed_str[1]) }, by: 'id')
        }

        // A sample without trims stops the run rather than being dropped or called untrimmed
        ch_with_trims = ch_bam_bai.join(ch_trims, by: 'id', remainder: true)

        ch_with_trims.subscribe { r ->
            if (r.bam == null || r.trim_OT == null) {
                error("ERROR: BAM/trims join has an unmatched element for id '${r.id}'.")
            }
        }

        called = RASTAIR_CALL(
            ch_with_trims
                .combine(reference)
                .map { r, ref ->
                    r + ref + args + record(parsed_trim_OT: r.trim_OT, parsed_trim_OB: r.trim_OB)
                }
        )

        methylkit = RASTAIR_METHYLKIT(
            called.map { r -> r + record(rastair_call_txt: r.txt) }
        )

        ch_rastair = called
            .join(methylkit, by: 'id')
            .join(ch_trims, by: 'id')
            .map { r ->
                record(id: r.id, mbias: r.mbias, call: r.txt, methylkit: r.methylkit, trim_OT: r.trim_OT, trim_OB: r.trim_OB)
            }
    }

    emit:
    rastair: Channel<RastairResult> = ch_rastair               // rastair 0.8
    rastair2: Channel<Rastair2Result> = ch_rastair2            // rastair 2
    rastair2_mbias: Channel<Rastair2Mbias> = ch_rastair2_mbias // rastair 2, paired-end samples without trims
}

// Write the trims of rastair 2 to the cutoffs file expected by the caller
process TRIMS_FILE {
    input:
    record(
        id: String,
        trim_OT: String,
        trim_OB: String
    )

    output:
    record(
        id: id,
        cutoffs: file('trims.cutoffs.txt'),
    )

    script:
    """
    printf '%s\\n%s\\n' '${trim_OT}' '${trim_OB}' > trims.cutoffs.txt
    """

    stub:
    """
    touch trims.cutoffs.txt
    """
}

record BamBai {
    id: String
    single_end: Boolean
    bam: Path
    bai: Path
}

record Reference {
    fasta: Path
    fai: Path
}

record TapsArgs {
    rastair_mbias_args: String?
    rastair_call_args: String?
    rastair2_mbias_args: String?
    rastair2_mbias_args2: String?
    rastair2_call_args: String?
    bcftools_stats_args: String?
}

record RastairResult {
    id: String
    mbias: Path?    // none when trims are given
    call: Path
    methylkit: Path
    trim_OT: String
    trim_OB: String
}

record Rastair2Result {
    id: String
    vcf: Path
    tbi: Path
    bed: Path
    bed_tbi: Path
    stats: Path
}

record Rastair2Mbias {
    id: String
    html: Path
    cutoffs: Path
}
