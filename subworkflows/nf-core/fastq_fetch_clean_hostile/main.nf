// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { HOSTILE_FETCH } from '../../../modules/nf-core/hostile/fetch/main'
include { HOSTILE_CLEAN } from '../../../modules/nf-core/hostile/clean/main'

workflow FASTQ_FETCH_CLEAN_HOSTILE {
    take:
    ch_reads: Channel<HostileReads>
    ch_reference: Channel<HostileReference>?
    index_name: String?
    args: HostileArgs

    main:
    if (!index_name && !ch_reference) {
        error("Provide either the reference index name for HOSTILE_FETCH or an existing reference path for HOSTILE_CLEAN.")
    }

    if (index_name && ch_reference) {
        error("Cannot provide both the reference index name for fetching and a reference path, please provide only one.")
    }

    if (index_name) {
        out_reference = HOSTILE_FETCH(
            channel.of(args + record(id: index_name, index_name: index_name))
        ).map { r -> record(reference_name: r.index_name, reference_dir: r.reference) }
    }
    else {
        out_reference = ch_reference
    }

    cleaned = HOSTILE_CLEAN(
        ch_reads.combine(out_reference).map { r, ref -> r + ref + args }
    )

    emit:
    reference: Channel<HostileReference> = out_reference
    samples: Channel<HostileCleaned> = cleaned
}

record HostileReads {
    id: String
    single_end: Boolean
    reads: Set<Path>
}

record HostileReference {
    reference_name: String
    reference_dir: Path
}

record HostileArgs {
    hostile_fetch_args: String?
    hostile_clean_args: String?
}

record HostileCleaned {
    id: String
    fastq: Set<Path>
    json: Path
}
