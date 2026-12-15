// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { CCNV_EXTRACT   } from '../../../modules/nf-core/ccnv/extract/main'
include { CCNV_REFERENCE } from '../../../modules/nf-core/ccnv/reference/main'

workflow BAM_CREATE_PON_CCNV {
    take:
    ch_bam_bai: Channel<BamBai>
    fasta_fai: Value<FastaFai>
    mappability: Value<Path?>
    gc: Value<GcContent>
    args: CreatePonCcnvArgs

    main:
    extracted = CCNV_EXTRACT(
        ch_bam_bai.combine(fasta_fai).map { r, ref -> r + ref + args }
    )

    // All samples sorted by id; nothing is emitted when there are no samples
    sorted = extracted
        .join(ch_bam_bai, by: 'id')
        .collect()
        .flatMap { items -> items.isEmpty() ? [] : [items.toSorted { r -> r.id }] }

    sheet = WRITE_CCNV_SAMPLESHEET(
        sorted.map { items ->
            record(id: 'ccnv_reference', lines: samplesheet_json_lines(items.collect { r -> record(filepath: r.ccnv.name, sex: r.sex, ff: r.ff) }))
        }
    )

    cohort = sorted
        .map { items -> record(id: 'ccnv_reference', ccnvs: items.collect { r -> r.ccnv }.toSet()) }
        .join(sheet, by: 'id')

    reference = CCNV_REFERENCE(
        cohort
            .combine(mappability: mappability)
            .combine(gc)
            .map { r, gc_data ->
                r + gc_data + args + record(cohort_yaml: r.sheet, cohort_ccnv: r.ccnvs)
            }
    )

    emit:
    ccnv_sample: Channel<CcnvSample> = extracted
    ccnv_reference: Channel<CcnvReference> = reference
}

// Writes the cohort samplesheet; lines are quoted individually so no heredoc indentation or terminator can interfere
process WRITE_CCNV_SAMPLESHEET {
    input:
    record(
        id: String,
        lines: List<String>
    )

    output:
    record(
        id: id,
        sheet: file('ccnv_samplesheet.json'),
    )

    script:
    def quoted = lines.collect { line -> "'" + line.replace("'", "'\\''") + "'" }.join(' ')
    """
    printf '%s\\n' ${quoted} > ccnv_samplesheet.json
    """

    stub:
    """
    touch ccnv_samplesheet.json
    """
}

// Pretty-printed JSON array of samples: filepath always, sex when non-empty, ff when set
def samplesheet_json_lines(rows: Iterable<SheetRow>) -> List<String> {
    def objects = rows.collect { row ->
        def fields = ["\"filepath\": ${json_string(row.filepath)}"] + (row.sex ? ["\"sex\": ${json_string(row.sex)}"] : []) + (row.ff != null ? ["\"ff\": ${row.ff}"] : [])
        def body = fields.collect { field -> "        ${field}" }.join(',\n')
        "    {\n${body}\n    }"
    }
    return "[\n${objects.join(',\n')}\n]".tokenize('\n')
}

def json_string(value: String) -> String {
    return '"' + value.replace('\\', '\\\\').replace('"', '\\"') + '"'
}

record BamBai {
    id: String
    reads: Path
    reads_index: Path
    sex: String?
    ff: Float?
}

record FastaFai {
    fasta: Path?
    fai: Path?
}

record GcContent {
    gc_content: Path?
    gc_content_index: Path?
}

record CreatePonCcnvArgs {
    ccnv_extract_args: String?
    ccnv_reference_args: String?
}

record SheetRow {
    filepath: String
    sex: String?
    ff: Float?
}

record CcnvSample {
    id: String
    ccnv: Path
}

record CcnvReference {
    id: String
    ccnv: Path
    qc_json: Path?
}
