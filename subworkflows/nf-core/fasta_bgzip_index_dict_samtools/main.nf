// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { HTSLIB_BGZIPTABIX } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { SAMTOOLS_DICT     } from '../../../modules/nf-core/samtools/dict/main'
include { SAMTOOLS_FAIDX    } from '../../../modules/nf-core/samtools/faidx/main'

workflow FASTA_BGZIP_INDEX_DICT_SAMTOOLS {
    take:
    ch_fasta: Channel<FastaSample>
    args: BgzipIndexDictArgs

    main:
    ch_bgzip = HTSLIB_BGZIPTABIX(
        ch_fasta.map { r ->
            r + args + record(infile: r.fasta, action: 'compress', make_index: false)
        }
    )

    ch_faidx = SAMTOOLS_FAIDX(
        ch_bgzip.map { r -> r + args + record(fasta: r.output, get_sizes: true) }
    )

    ch_dict = SAMTOOLS_DICT(
        ch_bgzip.map { r -> r + args + record(fasta: r.output) }
    )

    emit:
    fasta_fai_gzi_dict: Channel<FastaIndexed> = ch_bgzip
        .map { r -> record(id: r.id, fasta: r.output) }
        .join(ch_faidx, by: 'id')
        .join(ch_dict, by: 'id')
}

record FastaSample {
    id: String
    fasta: Path
}

record BgzipIndexDictArgs {
    htslib_bgziptabix_args: String?
    tabix_args: String?
    samtools_faidx_args: String?
    samtools_dict_args: String?
}

record FastaIndexed {
    id: String
    fasta: Path
    fai: Path?
    gzi: Path?
    sizes: Path?
    dict: Path
}
