// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run GATK4_MUTECT2, getepileupsummaries, calculatecontamination, learnreadorientationmodel and filtermutectcalls for tumor normal or tumor-only analyses

nextflow.enable.types = true

include { GATK4_CALCULATECONTAMINATION    } from '../../../modules/nf-core/gatk4/calculatecontamination/main'
include { GATK4_FILTERMUTECTCALLS         } from '../../../modules/nf-core/gatk4/filtermutectcalls/main'
include { GATK4_GETPILEUPSUMMARIES        } from '../../../modules/nf-core/gatk4/getpileupsummaries/main'
include { GATK4_LEARNREADORIENTATIONMODEL } from '../../../modules/nf-core/gatk4/learnreadorientationmodel/main'
include { GATK4_MUTECT2                   } from '../../../modules/nf-core/gatk4/mutect2/main'

workflow BAM_SOMATIC_VARIANT_CALLING_GATK {
    take:
    ch_input: Channel<SomaticInput>
    references: Value<SomaticReference>
    args: SomaticArgs

    main:

    mutect2 = GATK4_MUTECT2(
        ch_input.combine(references).map { r, ref ->
            r + ref + args + record(
                input: r.normal_input != null && r.normal_input_index != null ? [r.tumor_input, r.normal_input] : [r.tumor_input],
                input_index: r.normal_input != null && r.normal_input_index != null ? [r.tumor_input_index, r.normal_input_index] : [r.tumor_input_index],
            )
        }
    )

    // Generate artifactpriors using learnreadorientationmodel on the f1r2 output of GATK4_MUTECT2
    artifact_priors = GATK4_LEARNREADORIENTATIONMODEL(
        mutect2.map { r -> r + args + record(f1r2: [r.f1r2]) }
    )

    // Generate pileup summary tables using getepileupsummaries.
    // The id carries the sample type so that tumor and normal outputs get different names;
    // the sample id, sample type and the number of tables to expect for calculatecontamination ride along as extra fields.
    ch_pileup_in = ch_input.flatMap { r ->
        def count = r.normal_input != null && r.normal_input_index != null ? 2 : 1
        def tumor = record(
            id: "${r.id}_tumor",
            sample_type: 'tumor',
            sample_id: r.id,
            count: count,
            input: r.tumor_input,
            index: r.tumor_input_index,
        )
        count == 2
            ? [tumor, record(id: "${r.id}_normal", sample_type: 'normal', sample_id: r.id, count: count, input: r.normal_input, index: r.normal_input_index)]
            : [tumor]
    }

    pileups = GATK4_GETPILEUPSUMMARIES(
        ch_pileup_in.combine(references).map { r, ref ->
            r + ref + args + record(
                variants: ref.germline_resource,
                variants_tbi: ref.germline_resource_tbi,
            )
        }
    ).join(ch_pileup_in, by: 'id')

    // Restore the original sample id
    ch_pileup_table = pileups.map { r ->
        record(id: r.sample_id, sample_type: r.sample_type, table: r.table)
    }

    // Contamination and segmentation tables created using calculatecontamination on the pileup summary tables, tumor first, normal second
    ch_calculatecontamination_in = pileups
        .map { r -> tuple(r.sample_id, r.count, record(sample_type: r.sample_type, table: r.table)) }
        .groupBy()
        .map { sample_id, items ->
            def tumor = items.find { i -> i.sample_type == 'tumor' }
            record(
                id: sample_id,
                pileup: tumor.table,
                matched: items.find { i -> i.sample_type == 'normal' }?.table,
            )
        }

    contamination = GATK4_CALCULATECONTAMINATION(
        ch_calculatecontamination_in.map { r -> r + args }
    )

    // GATK4_MUTECT2 calls filtered by filtermutectcalls using the artifactpriors, contamination and segmentation tables
    ch_filtermutect_in = mutect2
        .join(artifact_priors, by: 'id', remainder: true)
        .join(contamination, by: 'id', remainder: true)

    ch_filtermutect_in.subscribe { r ->
        if (r.vcf == null || r.artifactprior == null || r.contamination == null) {
            error("BAM_SOMATIC_VARIANT_CALLING_GATK: filtermutectcalls inputs have an unmatched element for id '${r.id}'.")
        }
    }

    filtered = GATK4_FILTERMUTECTCALLS(
        ch_filtermutect_in.combine(references).map { r, ref ->
            r + ref + args + record(
                vcf_tbi: r.tbi,
                orientationbias: [r.artifactprior],
                segmentation: [r.segmentation],
                table: [r.contamination],
                output_prefix: "${r.id}.filtered",
            )
        }
    )

    emit:
    artifact_priors: Channel<SomaticArtifactPrior> = artifact_priors
    contamination: Channel<SomaticContamination> = contamination
    filtered: Channel<SomaticFiltered> = filtered
    mutect2: Channel<SomaticMutect2> = mutect2
    pileup_table: Channel<SomaticPileup> = ch_pileup_table
}

record SomaticInput {
    id: String
    tumor_input: Path
    tumor_input_index: Path
    normal_input: Path?
    normal_input_index: Path?
}

record SomaticReference {
    fasta: Path
    fai: Path
    gzi: Path?
    dict: Path
    alleles: Path?
    alleles_tbi: Path?
    germline_resource: Path
    germline_resource_tbi: Path
    panel_of_normals: Path?
    panel_of_normals_tbi: Path?
    intervals: Path?
}

record SomaticArgs {
    gatk4_mutect2_args: String?
    gatk4_learnreadorientationmodel_args: String?
    gatk4_getpileupsummaries_args: String?
    gatk4_calculatecontamination_args: String?
    gatk4_filtermutectcalls_args: String?
}

record SomaticArtifactPrior {
    id: String
    artifactprior: Path
}

record SomaticContamination {
    id: String
    contamination: Path
    segmentation: Path?
}

record SomaticFiltered {
    id: String
    vcf: Path
    tbi: Path
    stats: Path
}

record SomaticMutect2 {
    id: String
    vcf: Path
    tbi: Path
    stats: Path
    f1r2: Path?
}

record SomaticPileup {
    id: String
    sample_type: String
    table: Path
}
