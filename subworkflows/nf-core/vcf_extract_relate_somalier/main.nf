// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { SOMALIER_EXTRACT  } from '../../../modules/nf-core/somalier/extract/main'
include { SOMALIER_RELATE   } from '../../../modules/nf-core/somalier/relate/main'
include { HTSLIB_BGZIPTABIX } from '../../../modules/nf-core/htslib/bgziptabix/main'

workflow VCF_EXTRACT_RELATE_SOMALIER {
    take:
    ch_vcfs: Channel<VcfSample>
    fasta: Value<Reference>
    somalier_sites: Value<Path>
    ch_peds: Channel<PedFile>
    sample_groups: Path?
    args: SomalierArgs

    main:
    ch_with_tbi = ch_vcfs
        .filter { r -> r.tbi != null }
        .map { r -> record(id: r.id, vcf: r.vcf, tbi: r.tbi) }

    ch_no_tbi = ch_vcfs.filter { r -> r.tbi == null }

    ch_bgziptabix = HTSLIB_BGZIPTABIX(
        ch_no_tbi.map { r ->
            r + args + record(
                infile: r.vcf,
                action: 'compress',
                make_index: true,
                out_ext: r.vcf.name.endsWith('.bcf.gz') ? 'bcf' : 'vcf',
            )
        }
    )

    ch_somalierextract_input = ch_bgziptabix
        .map { r -> record(id: r.id, vcf: r.output, tbi: r.index) }
        .mix(ch_with_tbi)

    ch_extract = SOMALIER_EXTRACT(
        ch_somalierextract_input
            .combine(ref: fasta)
            .combine(sites: somalier_sites)
            .map { r -> r + r.ref + args + record(input: r.vcf, input_index: r.tbi) }
    )

    // Relate the extracts of each group (common_id, or the sample itself) once all count of them are there
    ch_extract_vcfs = ch_extract.join(ch_vcfs, by: 'id', remainder: true)

    ch_extract_vcfs.subscribe { r ->
        if (r.extract == null || r.count == null) {
            error("VCF_EXTRACT_RELATE_SOMALIER: extract and input vcf have an unmatched element for id '${r.id}'.")
        }
    }

    ch_grouped = ch_extract_vcfs
        .map { r -> tuple(r.common_id ?: r.id, r.count, r.extract) }
        .groupBy()
        .map { key, extracts -> record(id: key, extract: extracts.toSorted { f -> f.name }) }

    ch_peds
        .map { r -> r.id }
        .collect()
        .subscribe { ids ->
            if (ids.size() != ids.toSet().size()) {
                error("VCF_EXTRACT_RELATE_SOMALIER: input channel 'ch_peds' has duplicate ids; ids must be unique.")
            }
        }

    ch_grouped_peds = ch_grouped.join(ch_peds, by: 'id', remainder: true)

    ch_grouped_peds.subscribe { r ->
        if (r.extract == null || r.ped == null) {
            error("VCF_EXTRACT_RELATE_SOMALIER: extracts and ped files have an unmatched element for id '${r.id}'.")
        }
    }

    ch_relate = SOMALIER_RELATE(
        ch_grouped_peds
            .combine(sites: somalier_sites)
            .map { r -> r + args + record(sample_groups: sample_groups) }
    )

    emit:
    extract: Channel<Extracted> = ch_extract
    relate: Channel<Related> = ch_relate
}

record VcfSample {
    id: String
    vcf: Path
    tbi: Path?
    count: Integer
    common_id: String?
}

record PedFile {
    id: String
    ped: Path
}

record Reference {
    fasta: Path
    fai: Path
}

record SomalierArgs {
    htslib_bgziptabix_args: String?
    tabix_args: String?
    somalier_extract_args: String?
    somalier_relate_args: String?
}

record Extracted {
    id: String
    extract: Path
}

record Related {
    id: String
    html: Path
    pairs_tsv: Path
    samples_tsv: Path
}
