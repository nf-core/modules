// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Download the snpEff and VEP caches

nextflow.enable.types = true

include { ENSEMBLVEP_DOWNLOAD } from '../../../modules/nf-core/ensemblvep/download/main'
include { SNPEFF_DOWNLOAD     } from '../../../modules/nf-core/snpeff/download/main'

workflow CACHE_DOWNLOAD_ENSEMBLVEP_SNPEFF {
    take:
    ensemblvep_info: Channel<EnsemblvepInfo>
    snpeff_info: Channel<SnpeffInfo>
    ensemblvep_preflight_check: Boolean
    args: CacheDownloadArgs

    main:
    vep_cache = ENSEMBLVEP_DOWNLOAD(
        ensemblvep_info.map { r ->
            r + record(
                preflight_check: ensemblvep_preflight_check,
                ensemblvep_download_args: args.ensemblvep_download_args,
                output_prefix: "${r.cache_version}_${r.assembly}",
            )
        }
    )

    snpeff_caches = SNPEFF_DOWNLOAD(
        snpeff_info.map { r -> r + args }
    )

    emit:
    ensemblvep_cache: Channel<CacheOut> = vep_cache
    snpeff_cache: Channel<CacheOut> = snpeff_caches
}

record EnsemblvepInfo {
    id: String
    assembly: String
    species: String
    cache_version: String
}

record SnpeffInfo {
    id: String
    snpeff_db: String
}

record CacheDownloadArgs {
    ensemblvep_download_args: String?
    snpeff_download_args: String?
}

record CacheOut {
    id: String
    cache: Path
}
