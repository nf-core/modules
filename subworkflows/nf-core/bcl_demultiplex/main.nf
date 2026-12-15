// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Demultiplex Illumina BCL data using bcl-convert or bcl2fastq

nextflow.enable.types = true

include { BCLCONVERT } from '../../../modules/nf-core/bclconvert/main'
include { BCL2FASTQ  } from '../../../modules/nf-core/bcl2fastq/main'
include { MULTIQCSAV } from '../../../modules/nf-core/multiqcsav/main'

workflow BCL_DEMULTIPLEX {
    take:
    ch_flowcell: Channel<Flowcell>
    demultiplexer: String
    args: DemultiplexArgs

    main:

    // The flowcell id repeats across lanes, so each lane is keyed by `id` = <flowcell>.<lane>
    ch_runs = ch_flowcell.map { r ->
        r + record(id: r.lane ? "${r.id}.${r.lane}" : r.id, flowcell: r.id)
    }

    // Demultiplex the bcl files
    if (demultiplexer == 'bclconvert') {
        ch_bclconvert = BCLCONVERT(
            ch_runs.map { r -> r + args }
        )

        ch_demux = ch_bclconvert.map { r ->
            record(id: r.id, reports: r.reports, stats: null, logs: r.logs, interop: r.interop, undetermined: r.undetermined, autodetect_samplesheet: r.autodetect_samplesheet, sav_files: r.reports)
        }

        // Read groups come from the fastq_list.csv written by bcl-convert
        ch_fastq_with_meta = ch_bclconvert
            .join(ch_runs, by: 'id')
            .flatMap { r ->
                def rows = r.reports.resolve('fastq_list.csv').splitCsv(header: true)
                def candidates = rows.collect { row ->
                    def fastq1 = r.fastq.find { fq -> fq.name == row.Read1File.replaceFirst(/^.*\//, '') }
                    def fastq2 = row.Read2File ? r.fastq.find { fq -> fq.name == row.Read2File.replaceFirst(/^.*\//, '') } : null
                    if (fastq1 == null) {
                        error("fastq_list.csv of '${r.id}' lists ${row.Read1File}, which bcl-convert did not produce")
                    }
                    record(key: fastq2 ? "${fastq1.name}|${fastq2.name}" : fastq1.name, row: row, fastq1: fastq1, fastq2: fastq2)
                }
                // one entry per distinct fastq (pair)
                candidates
                    .collect { c -> c.key }
                    .toSet()
                    .collect { k -> candidates.find { c -> c.key == k } }
                    .collect { c ->
                        record(
                            id: c.fastq1.simpleName.replaceFirst(/_R[0-9]_001.*$/, ''),
                            flowcell: r.flowcell,
                            lane: r.lane,
                            samplename: null,
                            // RGPU is a custom column in the samplesheet containing the flowcell ID
                            readgroup: c.row.RGID
                                ? record(ID: c.row.RGID, PU: c.row.RGPU ? c.row.RGPU : "${r.flowcell}.${c.row.Lane}", SM: c.row.RGSM, LB: c.row.RGLB ? c.row.RGLB : '', PL: 'ILLUMINA')
                                : null,
                            single_end: c.fastq2 == null,
                            fastq: c.fastq2 ? [c.fastq1, c.fastq2] : [c.fastq1],
                        )
                    }
            }
    }
    else if (demultiplexer == 'bcl2fastq') {
        // Demultiplex the bcl files
        ch_bcl2fastq = BCL2FASTQ(
            ch_runs.map { r -> r + args }
        )

        ch_demux = ch_bcl2fastq.map { r ->
            record(id: r.id, reports: r.reports, stats: r.stats, logs: null, interop: r.interop, undetermined: r.undetermined, autodetect_samplesheet: null, sav_files: r.stats)
        }

        // One element per sample; the read group is taken from the first read of its first file
        ch_samples = ch_bcl2fastq
            .join(ch_runs, by: 'id')
            .flatMap { r ->
                def sample_ids = r.fastq.collect { fq -> fq.simpleName.replaceFirst(/_R[0-9]_001.*$/, '') }.toSet()
                sample_ids.collect { sample ->
                    def fqs = r.fastq.findAll { fq -> fq.simpleName.replaceFirst(/_R[0-9]_001.*$/, '') == sample }
                    record(id: "${r.id}_${sample}", sample: sample, flowcell: r.flowcell, lane: r.lane, fastq: fqs.toSorted { f -> f.name })
                }
            }

        ch_headers = FASTQ_HEADER(
            ch_samples.map { r -> record(id: r.id, fastq: r.fastq[0]) }
        )

        ch_fastq_with_meta = ch_samples
            .join(ch_headers, by: 'id')
            .map { r ->
                def line = r.header.trim()
                // CASAVA 1.8+ header: @<instrument>:<run>:<flowcell ID>:<lane>:<tile>:<x>:<y> <read>:<filtered>:<control>:<index>
                def fields = line.substring(1).tokenize(':')
                def samplename = r.sample.replaceFirst(/_S[0-9]+.*$/, '')
                def index = fields[-1] ==~ /.*[GATC+-].*/ ? fields[-1] : ''
                record(
                    id: r.sample,
                    flowcell: r.flowcell,
                    lane: r.lane,
                    samplename: samplename,
                    readgroup: line.startsWith('@')
                        ? record(ID: "${index}.${fields[3]}", SM: samplename, PL: 'ILLUMINA', PU: "${fields[2]}.${fields[3]}", LB: '')
                        : null,
                    single_end: r.fastq.size() == 1,
                    fastq: r.fastq,
                )
            }
    }
    else {
        error("demultiplexer must be 'bclconvert' or 'bcl2fastq', got '${demultiplexer}'")
    }

    // One report per flowcell: the lanes of a flowcell are merged
    ch_mqcsav_input = ch_runs
        .map { r ->
            def interop_dir = r.run_dir.resolve('InterOp')
            def interop = interop_dir.exists() ? interop_dir.listFiles().findAll { f -> f.name.endsWith('.bin') } : []
            def xml = files("${r.run_dir}/*.xml", checkIfExists: true)
            record(id: r.id, flowcell: r.flowcell, xml: xml, interop: interop)
        }
        .join(ch_demux.map { r -> record(id: r.id, sav_files: r.sav_files) }, by: 'id')
        .map { r -> tuple(r.flowcell, r) }
        .groupBy()
        .map { flowcell, lanes ->
            def sorted = lanes.toSorted { l -> l.id }
            record(
                id: flowcell,
                xml: sorted.collectMany { l -> l.xml }.toSet().toSorted { f -> f.name },
                interop_bin: sorted.collectMany { l -> l.interop }.toSet().toSorted { f -> "${f}" },
                extra_multiqc_files: sorted.collect { l -> l.sav_files }.toSet().toSorted { f -> "${f}" },
            )
        }

    ch_sav = MULTIQCSAV(
        ch_mqcsav_input.map { r -> r + args }
    )

    emit:
    // extract empty fastq files from the fastq channel
    fastq: Channel<FastqSample> = ch_fastq_with_meta.filter { r -> !r.fastq.any { fq -> fq.size() < 30 } }
    empty_fastq: Channel<FastqSample> = ch_fastq_with_meta.filter { r -> r.fastq.any { fq -> fq.size() < 30 } }
    demux: Channel<DemuxResult> = ch_demux
        .join(ch_runs, by: 'id')
        .map { r ->
        record(id: r.flowcell, lane: r.lane, reports: r.reports, stats: r.stats, logs: r.logs, interop: r.interop, undetermined: r.undetermined, autodetect_samplesheet: r.autodetect_samplesheet)
        }
    sav: Channel<SavReport> = ch_sav
}

// Read the first header line of a FASTQ file, as upstream did in-process with a gzip stream
process FASTQ_HEADER {
    input:
    record(
        id: String,
        fastq: Path
    )

    output:
    record(
        id: id,
        header: stdout(),
    )

    script:
    """
    gzip -cd ${fastq} | head -n 1 || true
    """

    stub:
    """
    echo '@A00834:183:HMTFYDRXX:1:1101:1000:1000 1:N:0:ACGTACGT+TGCATGCA'
    """
}

record Flowcell {
    id: String
    lane: Integer?
    samplesheet: Path
    run_dir: Path
}

record DemultiplexArgs {
    bclconvert_args: String?
    bcl2fastq_args: String?
    tar_args: String?
    tar_args2: String?
    multiqcsav_args: String?
}

record DemuxResult {
    id: String
    lane: Integer?
    reports: Path
    stats: Path?
    logs: Path?
    interop: Set<Path>
    undetermined: Path?
    autodetect_samplesheet: Path?
}

record FastqSample {
    id: String
    flowcell: String
    lane: Integer?
    samplename: String?
    readgroup: Record
    single_end: Boolean
    fastq: List<Path>
}

record SavReport {
    id: String
    report: Path
    data: Path
    plots: Path?
}
