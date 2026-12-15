// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { GUNZIP } from '../../../modules/nf-core/gunzip/main'
include { UNTAR  } from '../../../modules/nf-core/untar/main'
include { UNZIP  } from '../../../modules/nf-core/unzip/main'

workflow ARCHIVE_EXTRACT {
    take:
    archive: Channel<ArchiveIn>
    args: ArchiveExtractArgs

    main:
    // Archives are routed by extension in the order .tar.gz, .gz, .zip
    to_tar = archive.filter { r -> r.archive.name.endsWith('.tar.gz') }
    to_gz = archive.filter { r -> !r.archive.name.endsWith('.tar.gz') && r.archive.name.endsWith('.gz') }
    to_zip = archive.filter { r -> !r.archive.name.endsWith('.gz') && r.archive.name.endsWith('.zip') }

    // This is a confidence check
    not_extracted = archive.filter { r ->
        def name = r.archive.name
        !name.endsWith('.gz') && !name.endsWith('.zip')
    }
    not_extracted.subscribe { r -> log.warn("Archive not in an expected format: ${r.archive}") }

    gunzipped = GUNZIP(
        to_gz.map { r -> r + args }
    )

    untarred = UNTAR(
        to_tar.map { r -> r + args }
    )

    unzipped = UNZIP(
        to_zip.map { r -> r + args }
    )

    emit:
    extracted: Channel<Extracted> = gunzipped
        .map { r -> record(id: r.id, extracted: r.gunzip) }
        .mix(untarred.map { r -> record(id: r.id, extracted: r.untar) })
        .mix(unzipped.map { r -> record(id: r.id, extracted: r.unzipped_archive) })
    not_extracted: Channel<ArchiveIn> = not_extracted
}

record ArchiveIn {
    id: String
    archive: Path
}

record ArchiveExtractArgs {
    gunzip_args: String?
    untar_args: String?
    untar_args2: String?
    unzip_args: String?
}

record Extracted {
    id: String
    extracted: Path
}
