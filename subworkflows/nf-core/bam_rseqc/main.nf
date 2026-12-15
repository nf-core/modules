// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run RSeQC modules

nextflow.enable.types = true

include { RSEQC_BAMSTAT            } from '../../../modules/nf-core/rseqc/bamstat/main'
include { RSEQC_INNERDISTANCE      } from '../../../modules/nf-core/rseqc/innerdistance/main'
include { RSEQC_INFEREXPERIMENT    } from '../../../modules/nf-core/rseqc/inferexperiment/main'
include { RSEQC_JUNCTIONANNOTATION } from '../../../modules/nf-core/rseqc/junctionannotation/main'
include { RSEQC_JUNCTIONSATURATION } from '../../../modules/nf-core/rseqc/junctionsaturation/main'
include { RSEQC_READDISTRIBUTION   } from '../../../modules/nf-core/rseqc/readdistribution/main'
include { RSEQC_READDUPLICATION    } from '../../../modules/nf-core/rseqc/readduplication/main'
include { RSEQC_TIN                } from '../../../modules/nf-core/rseqc/tin/main'

workflow BAM_RSEQC {
    take:
    bam_bai: Channel<BamBai>
    bed: Value<Path>
    rseqc_modules: List<String>
    args: RseqcArgs

    main:
    ch_input = bam_bai
        .combine(bed: bed)
        .map { r -> r + args }

    bamstat = 'bam_stat' in rseqc_modules ? RSEQC_BAMSTAT(ch_input) : channel.empty()

    innerdistance = 'inner_distance' in rseqc_modules
        ? RSEQC_INNERDISTANCE(ch_input)
        : channel.empty()

    inferexperiment = 'infer_experiment' in rseqc_modules
        ? RSEQC_INFEREXPERIMENT(ch_input)
        : channel.empty()

    junctionannotation = 'junction_annotation' in rseqc_modules
        ? RSEQC_JUNCTIONANNOTATION(ch_input)
        : channel.empty()

    junctionsaturation = 'junction_saturation' in rseqc_modules
        ? RSEQC_JUNCTIONSATURATION(ch_input)
        : channel.empty()

    readdistribution = 'read_distribution' in rseqc_modules
        ? RSEQC_READDISTRIBUTION(ch_input)
        : channel.empty()

    readduplication = 'read_duplication' in rseqc_modules
        ? RSEQC_READDUPLICATION(ch_input)
        : channel.empty()

    tin = 'tin' in rseqc_modules ? RSEQC_TIN(ch_input) : channel.empty()

    emit:
    // Each step is optional, so the upstream per-file emits are one record channel per step
    bamstat: Channel<BamstatResult> = bamstat
    innerdistance: Channel<InnerdistanceResult> = innerdistance
    inferexperiment: Channel<InferexperimentResult> = inferexperiment
    junctionannotation: Channel<JunctionannotationResult> = junctionannotation
    junctionsaturation: Channel<JunctionsaturationResult> = junctionsaturation
    readdistribution: Channel<ReaddistributionResult> = readdistribution
    readduplication: Channel<ReadduplicationResult> = readduplication
    tin: Channel<TinResult> = tin
}

record BamBai {
    id: String
    single_end: Boolean
    bam: Path
    bai: Path
}

record RseqcArgs {
    rseqc_bamstat_args: String?
    rseqc_innerdistance_args: String?
    rseqc_inferexperiment_args: String?
    rseqc_junctionannotation_args: String?
    rseqc_junctionsaturation_args: String?
    rseqc_readdistribution_args: String?
    rseqc_readduplication_args: String?
    rseqc_tin_args: String?
}

record BamstatResult {
    id: String
    txt: Path
}

record InnerdistanceResult {
    id: String
    distance: Path?
    freq: Path?
    mean: Path?
    pdf: Path?
    rscript: Path?
}

record InferexperimentResult {
    id: String
    txt: Path
}

record JunctionannotationResult {
    id: String
    xls: Path
    rscript: Path
    log: Path
    bed: Path?
    interact_bed: Path?
    pdf: Path?
    events_pdf: Path?
}

record JunctionsaturationResult {
    id: String
    pdf: Path
    rscript: Path
}

record ReaddistributionResult {
    id: String
    txt: Path
}

record ReadduplicationResult {
    id: String
    seq_xls: Path
    pos_xls: Path
    pdf: Path
    rscript: Path
}

record TinResult {
    id: String
    txt: Path
    xls: Path
}
