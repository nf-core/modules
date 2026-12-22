include { CCNV_EXTRACT      } from '../../../modules/nf-core/ccnv/extract/main'
include { CCNV_REFERENCE     } from '../../../modules/nf-core/ccnv/reference/main'

workflow BAM_CREATE_PON_CCNV {

    take:
    ch_bam_bai      // channel: [ val(meta), path(reads), path(reads_index) ]
    ch_fasta_fai    // channel: [ val(meta2), path(fasta), path(fai) ]
    ch_mappability  // channel: [ val(meta3), path(mappability) ]
    ch_gc           // channel: [ val(meta4), path(gc), path(gc_index) ]

    main:

    CCNV_EXTRACT(ch_bam_bai, ch_fasta_fai)

    def ch_ccnv_sorted = CCNV_EXTRACT.out.ccnv
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .filter { items -> !items.isEmpty() }

    def ch_ccnv_sheet = ch_ccnv_sorted
        .map { items ->
            def rows = items.collect { row ->
                def meta = row[0]
                def ccnv = row[1]
                [filepath: ccnv.name] + (meta.sex ? [sex: meta.sex] : [:]) + (meta.ff != null ? [ff: meta.ff] : [:])
            }
            groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(rows))
        }
        .collectFile(name: 'ccnv_samplesheet.json', newLine: true)

    def ch_cohort_ccnv = ch_ccnv_sorted
        .map { items -> [items.collect { row -> row[1] }] }
        .combine(ch_ccnv_sheet)
        .map { ccnvs, sheet ->
            [[id: 'ccnv_reference'], sheet, ccnvs, [], []]
        }

    CCNV_REFERENCE(ch_cohort_ccnv, ch_mappability, ch_gc)

    emit:
    ccnv_sample       = CCNV_EXTRACT.out.ccnv      // channel: [ val(meta), path(ccnv) ]
    ccnv_reference    = CCNV_REFERENCE.out.ccnv    // channel: [ val(meta), path(ccnv) ]
    ccnv_reference_qc = CCNV_REFERENCE.out.qc_json // channel: [ val(meta), path(json) ]
}
