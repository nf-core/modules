// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { SEQKIT_FQ2FA      } from '../../../modules/nf-core/seqkit/fq2fa/main'
include { SEQKIT_REPLACE    } from '../../../modules/nf-core/seqkit/replace/main'
include { MIRDEEP2_MAPPER   } from '../../../modules/nf-core/mirdeep2/mapper/main'
include { MIRDEEP2_MIRDEEP2 } from '../../../modules/nf-core/mirdeep2/mirdeep2/main'

workflow FASTQ_FIND_MIRNA_MIRDEEP2 {
    take:
    ch_reads: Channel<MirnaReads>
    genome_fasta: Value<Path>
    bowtie_index: Value<BowtieIndex>
    mirna_mature_hairpin: Value<MirnaMatureHairpin>
    args: FindMirnaArgs

    main:

    ch_fasta = SEQKIT_FQ2FA(
        ch_reads.map { r -> r + args }
    )

    ch_fastx = SEQKIT_REPLACE(
        ch_fasta.map { r -> r + args + record(fastx: r.fasta, out_ext: 'fasta') }
    )

    ch_mapped = MIRDEEP2_MAPPER(
        ch_fastx.combine(bowtie_index).map { r, index ->
            r + args + record(reads: r.fastx, index_id: index.id, index: index.index)
        }
    )

    ch_outputs = MIRDEEP2_MIRDEEP2(
        ch_mapped.combine(fasta: genome_fasta).combine(mirna_mature_hairpin).map { r, refs ->
            r + refs + args + record(processed_reads: r.outputs[0], genome_mappings: r.outputs[1])
        }
    )

    emit:
    outputs: Channel<MirnaOutputs> = ch_outputs
}

record MirnaReads {
    id: String
    fastq: Path
}

record BowtieIndex {
    id: String
    index: Path
}

record MirnaMatureHairpin {
    mature: Path?
    hairpin: Path?
    mature_other_species: Path?
}

record FindMirnaArgs {
    seqkit_fq2fa_args: String?
    seqkit_replace_args: String?
    mirdeep2_mapper_args: String?
    mirdeep2_mirdeep2_args: String?
}

record MirnaOutputs {
    id: String
    outputs: Set<Path>
    pdfs: Path?
}
