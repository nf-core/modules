// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run VEP to annotate VCF files

nextflow.enable.types = true

include { ENSEMBLVEP_VEP } from '../../../modules/nf-core/ensemblvep/vep/main'

workflow VCF_ANNOTATE_ENSEMBLVEP {
    take:
    ch_vcf: Channel<VcfSample>
    fasta: Path?
    genome: String
    species: String
    cache_version: String
    cache: Path?
    extra_files: List<Path>
    gtf: Path?
    gtf_tbi: Path?
    args: VepArgs

    main:
    ch_vep = ENSEMBLVEP_VEP(
        ch_vcf.map { r ->
            r + args + record(
                genome: genome,
                species: species,
                cache_version: cache_version,
                cache: cache,
                fasta: fasta,
                extra_files: extra_files,
                gtf: gtf,
                gtf_tbi: gtf_tbi,
                output_prefix: "${r.id}.vep",
            )
        }
    )

    ch_vep.subscribe { r ->
        if ((r.vcf == null) != (r.tbi == null)) {
            error("VCF_ANNOTATE_ENSEMBLVEP: vcf and tbi have an unmatched element for id '${r.id}'.")
        }
    }

    emit:
    annotated: Channel<VepResult> = ch_vep
}

record VcfSample {
    id: String
    vcf: Path
    custom_extra_files: List<Path>
}

record VepArgs {
    ensemblvep_vep_args: String?
    tabix_args: String?
}

record VepResult {
    id: String
    vcf: Path?
    tbi: Path?
    json: Path?
    tab: Path?
    report: Path?
}
