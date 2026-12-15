// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Download FASTQ sequencing reads from the NCBI's Sequence Read Archive (SRA).

nextflow.enable.types = true

include { CUSTOM_SRATOOLSNCBISETTINGS } from '../../../modules/nf-core/custom/sratoolsncbisettings/main'
include { SRATOOLS_PREFETCH           } from '../../../modules/nf-core/sratools/prefetch/main'
include { SRATOOLS_FASTERQDUMP        } from '../../../modules/nf-core/sratools/fasterqdump/main'

workflow FASTQ_DOWNLOAD_PREFETCH_FASTERQDUMP_SRATOOLS {
    take:
    ch_sra_ids: Channel<SraId>
    dbgap_key: Path?
    args: SraDownloadArgs

    main:
    // Detect existing NCBI user settings or create new ones.
    ch_ncbi_settings = CUSTOM_SRATOOLSNCBISETTINGS(
        ch_sra_ids.map { r -> r.sra_id }.collect().map { ids ->
            record(id: 'ncbi_settings', ids: ids.toSorted().join(' '))
        }
    ).map { r -> r.ncbi_settings }

    // Prefetch sequencing reads in SRA format.
    ch_sra = SRATOOLS_PREFETCH(
        ch_sra_ids
            .combine(ncbi_settings: ch_ncbi_settings)
            .map { r -> r + args + record(certificate: dbgap_key) }
    )

    // Convert the SRA format into one or more compressed FASTQ files.
    ch_reads = SRATOOLS_FASTERQDUMP(
        ch_sra
            .join(ch_sra_ids, by: 'id')
            .combine(ncbi_settings: ch_ncbi_settings)
            .map { r -> r + args + record(certificate: dbgap_key) }
    )

    emit:
    reads: Channel<SraReads> = ch_reads
}

record SraId {
    id: String
    single_end: Boolean
    sra_id: String
}

record SraDownloadArgs {
    sratools_prefetch_args: String?
    retry_args: String?
    sratools_fasterqdump_args: String?
    pigz_args: String?
}

record SraReads {
    id: String
    reads: Set<Path>
}
