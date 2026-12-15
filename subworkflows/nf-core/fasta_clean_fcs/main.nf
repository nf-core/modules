// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { FCS_FCSADAPTOR } from '../../../modules/nf-core/fcs/fcsadaptor/main'
include { FCSGX_RUNGX    } from '../../../modules/nf-core/fcsgx/rungx/main'

workflow FASTA_CLEAN_FCS {
    take:
    ch_fasta: Channel<FcsSample>
    database: Value<Path>
    ramdisk_path: String?
    args: FcsArgs

    main:
    ch_adaptor = FCS_FCSADAPTOR(
        ch_fasta.map { r -> r + args + record(assembly: r.fasta) }
    )

    ch_cleaned_assembly = ch_fasta
        .join(ch_adaptor, by: 'id', remainder: true)
        .map { r ->
            record(id: r.id, taxid: r.taxid, fasta: r.cleaned_assembly ?: r.fasta)
        }

    ch_gx = FCSGX_RUNGX(
        ch_cleaned_assembly
            .combine(gxdb: database)
            .map { r -> r + args + record(ramdisk_path: ramdisk_path) }
    )

    emit:
    cleaned: Channel<FcsResult> = ch_cleaned_assembly
        .map { r -> record(id: r.id, taxid: r.taxid, cleaned_assembly: r.fasta) }
        .join(
            ch_adaptor.map { r ->
                record(id: r.id, adaptor_report: r.adaptor_report, adaptor_log: r.log, pipeline_args: r.pipeline_args, skipped_trims: r.skipped_trims)
            },
            by: 'id'
        )
        .join(
            ch_gx.map { r ->
                record(id: r.id, fcsgx_report: r.fcsgx_report, taxonomy_report: r.taxonomy_report, fcsgx_log: r.log, hits: r.hits)
            },
            by: 'id'
        )
}

record FcsSample {
    id: String
    taxid: String
    fasta: Path
}

record FcsArgs {
    fcs_fcsadaptor_args: String?
    fcsgx_rungx_args: String?
}

record FcsResult {
    id: String
    taxid: String
    cleaned_assembly: Path
    adaptor_report: Path
    adaptor_log: Path
    pipeline_args: Path
    skipped_trims: Path
    fcsgx_report: Path
    taxonomy_report: Path
    fcsgx_log: Path
    hits: Path?
}
