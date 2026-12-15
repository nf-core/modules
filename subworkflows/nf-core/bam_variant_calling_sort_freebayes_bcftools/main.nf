// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { FREEBAYES     } from '../../../modules/nf-core/freebayes/main'
include { BCFTOOLS_SORT } from '../../../modules/nf-core/bcftools/sort/main'

workflow BAM_VARIANT_CALLING_SORT_FREEBAYES_BCFTOOLS {
    take:
    ch_input: Channel<BamInput>
    fasta_fai: Value<FastaFai>
    samples: Path?
    populations: Path?
    cnv: Path?
    args: FreebayesSortArgs

    main:

    ch_vcf = FREEBAYES(
        ch_input.combine(fasta_fai).map { r, ref ->
            r + ref + args + record(
                fasta_fai: ref.fai,
                samples: samples,
                populations: populations,
                cnv: cnv,
            )
        }
    )

    // Sort VCF files; the output prefix differs from FREEBAYES (which also writes <id>.vcf.gz) so the output does not collide with the staged input
    ch_sorted = BCFTOOLS_SORT(
        ch_vcf.map { r -> r + args + record(output_prefix: "${r.id}_sorted") }
    )

    emit:
    vcf_index: Channel<VcfIndex> = ch_sorted
}

record BamInput {
    id: String
    input_1: Path
    input_1_index: Path
    input_2: Path?
    input_2_index: Path?
    target_bed: Path?
}

record FastaFai {
    fasta: Path
    fai: Path
}

record FreebayesSortArgs {
    freebayes_args: String?
    bcftools_sort_args: String?
}

record VcfIndex {
    id: String
    vcf: Path
    index: Path?
}
