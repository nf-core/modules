// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { GUNZIP                        } from '../../../modules/nf-core/gunzip/main'
include { SEQKIT_SEQ                    } from '../../../modules/nf-core/seqkit/seq/main'
include { SEQKIT_REPLACE as SEQKIT_DOTS } from '../../../modules/nf-core/seqkit/replace/main'
include { SAMTOOLS_FAIDX                } from '../../../modules/nf-core/samtools/faidx/main'
include { SAMTOOLS_DICT                 } from '../../../modules/nf-core/samtools/dict/main'

workflow FASTA_CLEAN_FAIDX {
    take:
    ch_reference: Channel<FastaIn>
    replace_dots: Boolean      // replace dots in headers with underscores in trimmed reference
    get_chromsizes: Boolean    // emit chromsizes
    get_dict: Boolean          // emit dict
    args: CleanFaidxArgs

    main:

    // Split inputs into zipped and unzipped so all downstream inputs are unzipped
    zipped = ch_reference.filter { r -> r.fasta.name.endsWith('.gz') }
    unzipped = ch_reference.filter { r -> !r.fasta.name.endsWith('.gz') }

    gunzipped = GUNZIP(
        zipped.map { r -> r + args + record(archive: r.fasta) }
    )

    unzipped_reference = unzipped
        .map { r -> record(id: r.id, fastx: r.fasta) }
        .mix(gunzipped.map { r -> record(id: r.id, fastx: r.gunzip) })

    // Uppercase the sequence and keep only the sequence id, not the full header
    seq = SEQKIT_SEQ(
        unzipped_reference.map { r -> r + args + record(output_prefix: "${r.id}.seq") }
    )

    // Replace `.` in headers with `_`, since `.` breaks some downstream tools
    if (replace_dots) {
        renamed_fasta = SEQKIT_DOTS(
            seq.map { r -> r + args + record(out_ext: "fasta") }
        ).map { r -> record(id: r.id, fasta: r.fastx) }
    }
    else {
        renamed_fasta = seq.map { r -> record(id: r.id, fasta: r.fastx) }
    }

    //         OPTIONALLY EMIT CHROMOSOME SIZES FILE
    faidx = SAMTOOLS_FAIDX(
        renamed_fasta.map { r -> r + args + record(get_sizes: get_chromsizes) }
    )

    stats = GENOME_STATS(faidx)

    dict = SAMTOOLS_DICT(
        renamed_fasta.filter { _r -> get_dict }.map { r -> r + args }
    )

    emit:
    reference: Channel<CleanReference> = renamed_fasta
        .join(faidx, by: 'id')
        .join(stats.map { r -> record(id: r.id, sequence_description: r.json) }, by: 'id')
    dict: Channel<CleanDict> = dict
}

// Summarise the sequence lengths of a fasta index as JSON
process GENOME_STATS {
    executor "local"

    input:
    record(
        id: String,
        fai: Path
    )

    output:
    record(
        id: id,
        json: file("*.json"),
    )

    exec:
    def outfile = task.workDir.resolve("${id}.json")

    def lengths = fai.text
        .readLines()
        .findAll { line -> line.trim() }
        .collect { line -> line.tokenize('\t')[1].toLong() }

    def entries = ["    \"n_sequences\": ${lengths.size()}", "    \"total_length\": ${lengths.sum() ?: 0L}"]
    if (lengths) {
        entries = entries + ["    \"max_length\": ${lengths.max()}"]
    }

    outfile.text = "{\n${entries.join(',\n')}\n}"
}

record FastaIn {
    id: String
    fasta: Path
}

record CleanFaidxArgs {
    gunzip_args: String?
    seqkit_seq_args: String?
    seqkit_replace_args: String?
    samtools_faidx_args: String?
    samtools_dict_args: String?
}

record CleanReference {
    id: String
    fasta: Path
    fai: Path
    sizes: Path?
    sequence_description: Path
}

record CleanDict {
    id: String
    dict: Path
}
