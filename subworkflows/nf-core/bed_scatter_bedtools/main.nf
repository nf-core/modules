// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BEDTOOLS_SPLIT } from '../../../modules/nf-core/bedtools/split/main'

workflow BED_SCATTER_BEDTOOLS {
    take:
    ch_bed: Channel<BedScatter>
    args: BedScatterArgs

    main:
    split = BEDTOOLS_SPLIT(
        ch_bed.map { r -> r + args + record(count: r.scatter_count) }
    )

    // The scatter count is the number of files actually created, which may differ from the requested count in edge cases
    scattered = split.flatMap { r ->
        def beds = r.beds.toSorted { f -> f.name }
        beds.collect { bed ->
            record(id: "${r.id}_${bed.baseName}", sample_id: r.id, bed: bed, scatter_count: beds.size())
        }
    }

    emit:
    scattered_beds: Channel<ScatteredBed> = scattered
}

record BedScatter {
    id: String
    bed: Path
    scatter_count: Integer
}

record BedScatterArgs {
    bedtools_split_args: String?
}

record ScatteredBed {
    id: String
    sample_id: String
    bed: Path
    scatter_count: Integer
}
