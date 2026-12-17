include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_TARGET } from '../../../modules/nf-core/cnvkit/coverage/main'
include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_ANTITARGET } from '../../../modules/nf-core/cnvkit/coverage/main'
include { CNVKIT_FIX                                } from '../../../modules/nf-core/cnvkit/fix/main'
include { CNVKIT_SEGMENT                            } from '../../../modules/nf-core/cnvkit/segment/main'
include { CNVKIT_CALL                               } from '../../../modules/nf-core/cnvkit/call/main'
include { CNVKIT_EXPORT                             } from '../../../modules/nf-core/cnvkit/export/main'

workflow BAM_COVERAGE_FIX_SEGMENT_CALL_CNVKIT {
    take:
    ch_alignment_file       // channel: [ val(meta), path(alignment_file), path(alignment_index)] alignment_file can be bam, cram or bedgraph
    ch_targets              // channel: [ val(meta2), path(interval) ]
    ch_antitargets          // channel: [ val(meta3), path(interval) ]
    ch_fasta                // channel: [ val(meta4), path(fasta), path(index)] optional: [[:],[],[]]
    ch_reference            // channel: [ val(meta5), path(reference_cnn)]
    ch_vcf                  // channel: [ val(meta), path(vcf)] optional: Channel.empty()

    main:
    // Attach BED file to every sample: [ meta, alignment, index, bed ]
    ch_target_input = ch_alignment_file
        .combine(ch_targets.map { meta, bed -> bed})
    ch_antitarget_input = ch_alignment_file
        .combine(ch_antitargets.map { meta, bed -> bed})

    // coverage processes require ext.prefix, see meta.yml
    CNVKIT_COVERAGE_TARGET ( ch_target_input, ch_fasta.first() )
    CNVKIT_COVERAGE_ANTITARGET ( ch_antitarget_input, ch_fasta.first() )

    ch_fix_input = CNVKIT_COVERAGE_TARGET.out.coverage  // make sure the target and antitargetfile match for each sample
        .join(CNVKIT_COVERAGE_ANTITARGET.out.coverage, failOnDuplicate: true, failOnMismatch: true)
        .combine(ch_reference.map { meta5, reference_cnn -> reference_cnn})

    CNVKIT_FIX ( ch_fix_input)
    CNVKIT_SEGMENT ( CNVKIT_FIX.out.copy_number_ratio)

    ch_call_input = CNVKIT_SEGMENT.out.segments
        .join(ch_vcf, remainder: true)
        .filter { meta, cns, vcf -> cns != null }
        .map    { meta, cns, vcf -> [ meta, cns, vcf ?: [] ] }

    // the call process requires ext.prefix, see meta.yml
    CNVKIT_CALL ( ch_call_input )

    // the export process requires that the desired output format is added via ext.args. see meta.yml
    CNVKIT_EXPORT( CNVKIT_CALL.out.cns )

    emit:
    target_coverage     = CNVKIT_COVERAGE_TARGET.out.coverage       // channel: [ val(meta), path(cnn) ]
    antitarget_coverage = CNVKIT_COVERAGE_ANTITARGET.out.coverage   // channel: [ val(meta), path(cnn) ]
    cnr                 = CNVKIT_FIX.out.copy_number_ratio          // channel: [ val(meta), path(cnr) ]
    segments            = CNVKIT_SEGMENT.out.segments               // channel: [ val(meta), path(cns) ]
    calls               = CNVKIT_CALL.out.cns                       // channel: [ val(meta), path(cns) ]
    output              = CNVKIT_EXPORT.out.output                  // channel: [ val(meta), path(output) ] format set via ext.args (e.g. vcf)

}
