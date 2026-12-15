// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { FREYJA_VARIANTS } from '../../../modules/nf-core/freyja/variants/main'
include { FREYJA_UPDATE   } from '../../../modules/nf-core/freyja/update/main'
include { FREYJA_DEMIX    } from '../../../modules/nf-core/freyja/demix/main'
include { FREYJA_BOOT     } from '../../../modules/nf-core/freyja/boot/main'

workflow BAM_VARIANT_DEMIX_BOOT_FREYJA {
    take:
    bam: Channel<BamSample>
    fasta_fai: Value<FastaFai>
    skip_boot: Boolean
    repeats: String
    db_name: String
    barcodes: Path?
    lineages_meta: Path?
    lineages_topology: Path?
    args: FreyjaArgs

    main:
    called = FREYJA_VARIANTS(
        bam.combine(fasta_fai).map { r, ref -> r + ref + args }
    )

    variants = called.map { r -> record(id: r.id, variants: r.variants[0], depths: r.variants[1]) }

    // Update the database if none are given.
    database = channel.value(record(barcodes: barcodes, lineages_meta: lineages_meta, lineages_topology: lineages_topology))

    if (barcodes == null) {
        // Throw warning if lineages_meta or topology are provided but no barcodes
        if (lineages_meta != null || lineages_topology != null) {
            log.warn("Lineage metadata or topology provided without barcodes. The database will be updated but the provided metadata/topology will be ignored.")
        }
        updated = FREYJA_UPDATE(args + record(id: db_name, db_name: db_name))
        database = updated.map { r -> record(barcodes: r.barcodes, lineages_meta: r.lineages_meta, lineages_topology: r.lineages_topology) }
    }

    ch_demix_input = variants
        .combine(database)
        .map { r, db -> r + db + args + record(repeats: repeats) }

    // demix and define minimum variant abundances
    demix = FREYJA_DEMIX(ch_demix_input)

    // Perform bootstrapping to get more accurate estimates of abundances
    boot = !skip_boot ? FREYJA_BOOT(ch_demix_input) : channel.empty()

    emit:
    variants: Channel<FreyjaVariants> = variants
    demix: Channel<FreyjaDemix> = demix
    boot: Channel<FreyjaBoot> = boot
    database: Value<FreyjaDatabase> = database
}

record BamSample {
    id: String
    bam: Path
}

record FastaFai {
    fasta: Path
    fai: Path
}

record FreyjaArgs {
    freyja_variants_args: String?
    freyja_update_args: String?
    freyja_demix_args: String?
    freyja_boot_args: String?
}

record FreyjaVariants {
    id: String
    variants: Path
    depths: Path
}

record FreyjaDemix {
    id: String
    demix: Path
}

record FreyjaBoot {
    id: String
    lineages: Path
    summarized: Path
}

record FreyjaDatabase {
    barcodes: Path
    lineages_meta: Path?
    lineages_topology: Path?
}
