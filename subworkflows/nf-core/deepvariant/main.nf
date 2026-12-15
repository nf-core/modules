// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { DEEPVARIANT_MAKEEXAMPLES        } from '../../../modules/nf-core/deepvariant/makeexamples/main'
include { DEEPVARIANT_CALLVARIANTS        } from '../../../modules/nf-core/deepvariant/callvariants/main'
include { DEEPVARIANT_POSTPROCESSVARIANTS } from '../../../modules/nf-core/deepvariant/postprocessvariants/main'

workflow DEEPVARIANT {
    take:
    ch_input: Channel<DeepvariantInput>
    reference: Value<DeepvariantReference>
    with_phasing: Boolean
    args: DeepvariantArgs

    main:
    examples = DEEPVARIANT_MAKEEXAMPLES(
        ch_input
            .combine(reference)
            .map { r, ref -> r + ref + args + record(with_phasing: with_phasing) }
    )

    calls = DEEPVARIANT_CALLVARIANTS(
        examples.map { r ->
            r + args + record(make_examples_tfrecords: r.examples.toSorted { f -> f.name })
        }
    )

    // Input to postprocessing step needs both the gvcfs from MAKEEXAMPLES and the variant
    // calls from CALLVARIANTS. Joining on id, which is assumed to be unique.
    postproc_input = calls
        .join(
            examples,
            by: 'id',
            remainder: true,
        )
        .join(ch_input.map { r -> record(id: r.id, source: record(intervals: r.intervals)) }, by: 'id', remainder: true)

    postproc_input.subscribe { r ->
        if (r.call_variants_tfrecords == null || r.gvcf == null || r.source == null) {
            error("DEEPVARIANT: call variants, make examples and input have an unmatched element for id '${r.id}'.")
        }
    }

    postprocessed = DEEPVARIANT_POSTPROCESSVARIANTS(
        postproc_input.combine(reference).map { r, ref ->
            r + ref + args + record(
                variant_calls_tfrecord_files: [r.call_variants_tfrecords],
                gvcf_tfrecords: r.gvcf.toSorted { f -> f.name },
                small_model_calls: r.small_model_calls?.toSorted { f -> f.name },
                phase_inputs: r.read_phase_inputs?.toSorted { f -> f.name },
                intervals: r.source.intervals,
            )
        }
    )

    emit:
    samples: Channel<DeepvariantResult> = postprocessed
}

record DeepvariantInput {
    id: String
    input: Path
    index: Path
    intervals: Path?
}

record DeepvariantReference {
    fasta: Path
    fai: Path
    gzi: Path?
    par_bed: Path?
}

record DeepvariantArgs {
    deepvariant_makeexamples_args: String?
    deepvariant_callvariants_args: String?
    deepvariant_postprocessvariants_args: String?
}

record DeepvariantResult {
    id: String
    vcf: Path
    vcf_index: Path
    gvcf: Path
    gvcf_index: Path
    phased_reads_switches: Path?
    phased_reads_corrected: Path?
}
