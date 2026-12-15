// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Runs FGBIO tools to remove UMI tags from FASTQ reads
// Convert them to unmapped BAM file, map them to the reference genome,
// use the mapped information to group UMIs and generate consensus reads

nextflow.enable.types = true

include { BWAMEM2_INDEX                                         } from '../../../modules/nf-core/bwamem2/index/main'
include { BWAMEM2_MEM as BWAMEM2_MEM_POST                       } from '../../../modules/nf-core/bwamem2/mem/main'
include { BWAMEM2_MEM as BWAMEM2_MEM_PRE                        } from '../../../modules/nf-core/bwamem2/mem/main'
include { BWA_INDEX as BWAMEM1_INDEX                            } from '../../../modules/nf-core/bwa/index/main'
include { BWA_MEM as BWAMEM1_MEM_POST                           } from '../../../modules/nf-core/bwa/mem/main'
include { BWA_MEM as BWAMEM1_MEM_PRE                            } from '../../../modules/nf-core/bwa/mem/main'
include { FGBIO_CALLDUPLEXCONSENSUSREADS as CALLDUPLEXCONSENSUS } from '../../../modules/nf-core/fgbio/callduplexconsensusreads/main'
include { FGBIO_CALLMOLECULARCONSENSUSREADS as CALLUMICONSENSUS } from '../../../modules/nf-core/fgbio/callmolecularconsensusreads/main'
include { FGBIO_FASTQTOBAM as FASTQTOBAM                        } from '../../../modules/nf-core/fgbio/fastqtobam/main'
include { FGBIO_FILTERCONSENSUSREADS as FILTERCONSENSUS         } from '../../../modules/nf-core/fgbio/filterconsensusreads/main'
include { FGBIO_GROUPREADSBYUMI as GROUPREADSBYUMI              } from '../../../modules/nf-core/fgbio/groupreadsbyumi/main'
include { FGBIO_ZIPPERBAMS as ZIPPERBAMS_POST                   } from '../../../modules/nf-core/fgbio/zipperbams/main'
include { FGBIO_ZIPPERBAMS as ZIPPERBAMS_PRE                    } from '../../../modules/nf-core/fgbio/zipperbams/main'
include { SAMTOOLS_FASTQ as BAM2FASTQ_POST                      } from '../../../modules/nf-core/samtools/fastq/main'
include { SAMTOOLS_FASTQ as BAM2FASTQ_PRE                       } from '../../../modules/nf-core/samtools/fastq/main'
include { SAMTOOLS_SORT as SORTBAM                              } from '../../../modules/nf-core/samtools/sort/main'

workflow FASTQ_CREATE_UMI_CONSENSUS_FGBIO {
    take:
    reads: Channel<ReadsSample>
    fasta_fai_dict: Value<Reference>
    bwa_index: Path?                 // optional: the index is built from the reference when not given
    groupreadsbyumi_strategy: String // grouping strategy, e.g. "Adjacency"
    aligner: String                  // "bwa-mem" or "bwa-mem2"
    duplex: Boolean                  // true or false depending on UMI structure
    min_reads: String                // One integer (for non-duplex) or a string of up-to three space-separated numbers for duplex sequencing
    min_baseq: Integer
    max_base_error_rate: Float       // Maximum base error rate for consensus building
    args: FgbioConsensusArgs

    main:
    ch_ubam = FASTQTOBAM(
        reads.map { r -> r + args + record(extension: 'bam') }
    )

    // single_end is not part of the module outputs and is carried through by id
    ch_single_end = reads.map { r -> record(id: r.id, single_end: r.single_end) }

    // in order to map uBAM using BWA MEM, we need to convert uBAM to FASTQ
    ch_fastq_pre = BAM2FASTQ_PRE(
        ch_ubam.join(ch_single_end, by: 'id').map { r ->
            r + record(
                input: r.bam,
                interleave: false,
                samtools_fastq_args: args.samtools_fastq_pre_args,
            )
        }
    )

    // the user can choose here to use either bwa-mem (default) or bwa-mem2
    index_input = fasta_fai_dict.map { ref -> ref + args + record(id: 'reference') }
    if (bwa_index) {
        bwaindex = channel.value(bwa_index)
    }
    else if (aligner == "bwa-mem") {
        bwaindex = BWAMEM1_INDEX(index_input).map { r -> r.index }
    }
    else {
        bwaindex = BWAMEM2_INDEX(index_input).map { r -> r.index }
    }
    fasta = fasta_fai_dict.map { ref -> ref.fasta }

    ch_align_pre = ch_fastq_pre
        .combine(index: bwaindex)
        .combine(fasta: fasta)
        .map { r ->
            r + record(
                reads: r.fastq.toSorted { f -> f.name },
                sort_bam: false,
                bwa_mem_args: args.bwa_mem_pre_args,
                bwamem2_mem_args: args.bwa_mem_pre_args,
                samtools_args: args.samtools_pre_args,
                output_prefix: "${r.id}_mapped",
            )
        }

    if (aligner == "bwa-mem") {
        ch_mapped_pre = BWAMEM1_MEM_PRE(ch_align_pre)
    }
    else {
        ch_mapped_pre = BWAMEM2_MEM_PRE(ch_align_pre)
    }

    // in order to tag mates information in the BAM file
    // FGBIO tool ZipperBams is used to merge info from mapped and unmapped BAM files
    ch_zipped_pre = ZIPPERBAMS_PRE(
        ch_mapped_pre
            .map { r -> record(id: r.id, mapped_bam: r.bam) }
            .join(ch_ubam.map { r -> record(id: r.id, unmapped_bam: r.bam) }, by: 'id')
            .combine(fasta_fai_dict)
            .map { r, ref ->
                r + ref + record(
                    index: ref.fai,
                    fgbio_zipperbams_args: args.fgbio_zipperbams_pre_args,
                    fgbio_zipperbams_args2: args.fgbio_zipperbams_pre_args2,
                )
            }
    )

    // appropriately tagged reads are now grouped by UMI information
    // For multiplex PCR and similar data where reads' genomic positions are fixed by the primers
    // it is recommended to use --strategy Identity to reduce runtime at the expense of lower accuracy
    // For duplex UMIs reads MUST be grouped using --strategy paired
    ch_grouped = GROUPREADSBYUMI(
        ch_zipped_pre.map { r -> r + args + record(strategy: groupreadsbyumi_strategy) }
    )

    if (duplex) {
        // this is executed if the library contains duplex UMIs
        ch_consensus = CALLDUPLEXCONSENSUS(
            ch_grouped.map { r ->
                r + args + record(grouped_bam: r.bam, min_reads: min_reads, min_baseq: min_baseq)
            }
        )
    }
    else {
        // using the above created groups, a consensus across reads in the same group
        // can be called
        // this will emit a consensus BAM file
        ch_consensus = CALLUMICONSENSUS(
            ch_grouped.map { r ->
                r + args + record(
                    grouped_bam: r.bam,
                    min_reads: min_reads.toInteger(),
                    min_baseq: min_baseq,
                )
            }
        )
    }

    ch_filtered = FILTERCONSENSUS(
        ch_consensus.combine(fasta_fai_dict).map { r, ref ->
            r + ref + args + record(
                index: ref.fai,
                min_reads: min_reads,
                min_baseq: min_baseq,
                max_base_error_rate: max_base_error_rate,
            )
        }
    )

    // now the consensus uBAM needs to be converted into FASTQ again
    // to be aligned
    ch_fastq_post = BAM2FASTQ_POST(
        ch_filtered.join(ch_single_end, by: 'id').map { r ->
            r + record(
                input: r.bam,
                interleave: false,
                samtools_fastq_args: args.samtools_fastq_post_args,
            )
        }
    )

    ch_align_post = ch_fastq_post
        .combine(index: bwaindex)
        .combine(fasta: fasta)
        .map { r ->
            r + record(
                reads: r.fastq.toSorted { f -> f.name },
                sort_bam: false,
                bwa_mem_args: args.bwa_mem_post_args,
                bwamem2_mem_args: args.bwa_mem_post_args,
                samtools_args: args.samtools_post_args,
                output_prefix: "${r.id}_consensus_mapped",
            )
        }

    if (aligner == "bwa-mem") {
        ch_mapped_post = BWAMEM1_MEM_POST(ch_align_post)
    }
    else {
        ch_mapped_post = BWAMEM2_MEM_POST(ch_align_post)
    }

    // in order to tag mates information in the BAM file
    // FGBIO tool ZipperBams is used to merge info from mapped and unmapped BAM files
    ch_zipped_post = ZIPPERBAMS_POST(
        ch_mapped_post
            .map { r -> record(id: r.id, mapped_bam: r.bam) }
            .join(ch_consensus.map { r -> record(id: r.id, unmapped_bam: r.bam) }, by: 'id')
            .combine(fasta_fai_dict)
            .map { r, ref ->
                r + ref + record(
                    index: ref.fai,
                    fgbio_zipperbams_args: args.fgbio_zipperbams_post_args,
                    fgbio_zipperbams_args2: args.fgbio_zipperbams_post_args2,
                )
            }
    )

    // finally sort bam file
    ch_sorted = SORTBAM(
        ch_zipped_post.combine(fasta_fai_dict).map { r, ref ->
            r + ref + args + record(
                bam: [r.bam],
                index_format: '',
                output_prefix: "${r.id}_sorted",
            )
        }
    )

    emit:
    samples: Channel<UmiConsensusSample> = ch_ubam
        .map { r -> record(id: r.id, ubam: r.bam) }
        .join(ch_grouped.map { r -> record(id: r.id, groupbam: r.bam) }, by: 'id')
        .join(ch_consensus.map { r -> record(id: r.id, consensusbam: r.bam) }, by: 'id')
        .join(ch_sorted.map { r -> record(id: r.id, mappedconsensusbam: r.bam) }, by: 'id')
}

record ReadsSample {
    id: String
    single_end: Boolean
    reads: List<Path>
}

record Reference {
    fasta: Path
    fai: Path
    dict: Path
}

record FgbioConsensusArgs {
    fgbio_fastqtobam_args: String?
    samtools_fastq_pre_args: String?
    bwa_index_args: String?
    bwamem2_index_args: String?
    bwa_mem_pre_args: String?
    samtools_pre_args: String?
    fgbio_zipperbams_pre_args: String?
    fgbio_zipperbams_pre_args2: String?
    fgbio_groupreadsbyumi_args: String?
    fgbio_callduplexconsensusreads_args: String?
    fgbio_callmolecularconsensusreads_args: String?
    fgbio_filterconsensusreads_args: String?
    samtools_fastq_post_args: String?
    bwa_mem_post_args: String?
    samtools_post_args: String?
    fgbio_zipperbams_post_args: String?
    fgbio_zipperbams_post_args2: String?
    samtools_sort_args: String?
}

record UmiConsensusSample {
    id: String
    ubam: Path
    groupbam: Path
    consensusbam: Path
    mappedconsensusbam: Path?
}
