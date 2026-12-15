// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

// Run VEP and/or SNPEFF to annotate VCF files

nextflow.enable.types = true

include { BCFTOOLS_CONCAT                   } from '../../../modules/nf-core/bcftools/concat/main'
include { BCFTOOLS_PLUGINSCATTER            } from '../../../modules/nf-core/bcftools/pluginscatter/main'
include { BCFTOOLS_SORT                     } from '../../../modules/nf-core/bcftools/sort/main'
include { ENSEMBLVEP_VEP                    } from '../../../modules/nf-core/ensemblvep/vep/main'
include { SNPEFF_SNPEFF                     } from '../../../modules/nf-core/snpeff/snpeff/main'
include { HTSLIB_BGZIPTABIX as COMPRESS_VCF } from '../../../modules/nf-core/htslib/bgziptabix/main'
include { HTSLIB_BGZIPTABIX as INDEX_VCF    } from '../../../modules/nf-core/htslib/bgziptabix/main'

workflow VCF_ANNOTATE_ENSEMBLVEP_SNPEFF {
    take:
    ch_vcf: Channel<VcfSample>
    fasta: Path?
    vep_genome: String         // genome to use
    vep_species: String        // species to use
    vep_cache_version: String  // cache version to use
    vep_cache: Path?
    vep_extra_files: List<Path>    // optional
    snpeff_db: String          // the db version to use for snpEff
    snpeff_cache: Path?
    tools_to_use: List<String> // a list of tools to use options are: ["ensemblvep", "snpeff"]
    sites_per_chunk: Integer?  // the amount of variants per scattered VCF
    vep_gtf: Path?                 // optional, mutually exclusive with vep_cache
    vep_gtf_tbi: Path?
    args: AnnotateArgs

    main:
    // Scatter if sites_per_chunk is set up
    if (sites_per_chunk) {
        // Scatter the input VCFs into multiple VCFs
        // Each scattered VCF holds `sites_per_chunk` variants; lower values create more files
        scattered = BCFTOOLS_PLUGINSCATTER(
            ch_vcf.map { r -> r + args + record(sites_per_chunk: sites_per_chunk) }
        )

        // Create an entry for each scattered VCF and re-add the sample specific custom files.
        // The new id gets an `_annotated` suffix to disambiguate the VEP output from its input;
        // each chunk also keeps the original id and the count of scattered VCFs
        ch_scatter = scattered
            .flatMap { r ->
                def vcfs = r.scatter.toSorted { f -> f.name }
                vcfs.collect { vcf -> record(id: r.id, vcf: vcf, count: vcfs.size()) }
            }
            .join(ch_vcf.map { r -> record(id: r.id, custom_extra_files: r.custom_extra_files) }, by: 'id')
            .map { r ->
                def new_id = "${r.id}${r.vcf.name.replace(r.id, '').tokenize('.')[0]}_annotated"
                r + record(id: new_id, orig_id: r.id)
            }
        ch_vep_input = ch_scatter.map { r -> record(id: r.id, vcf: r.vcf, custom_extra_files: r.custom_extra_files) }
    }
    else {
        // Use the normal input when no scattering has to be performed
        ch_scatter = channel.empty()
        ch_vep_input = ch_vcf.map { r -> record(id: r.id, vcf: r.vcf, custom_extra_files: r.custom_extra_files) }
    }

    // Annotate with ensemblvep if it's part of the requested tools
    if ("ensemblvep" in tools_to_use) {
        vep = ENSEMBLVEP_VEP(
            ch_vep_input.map { r ->
                r + args + record(
                    genome: vep_genome,
                    species: vep_species,
                    cache_version: vep_cache_version,
                    cache: vep_cache,
                    fasta: fasta,
                    extra_files: vep_extra_files,
                    gtf: vep_gtf,
                    gtf_tbi: vep_gtf_tbi,
                    tabix_args: args.vep_tabix_args,
                    output_prefix: "${r.id}.vep",
                )
            }
        )
        ch_vep_output = vep
            .filter { r -> r.vcf != null }
            .map { r -> record(id: r.id, vcf: r.vcf) }
        ch_vep_reports = vep
            .filter { r -> r.report != null }
            .map { r -> record(id: r.id, report: r.report) }
    }
    else {
        ch_vep_output = ch_vep_input.map { r -> record(id: r.id, vcf: r.vcf) }
        ch_vep_reports = channel.empty()
    }

    // Annotate with snpeff if it's part of the requested tools
    if ("snpeff" in tools_to_use) {
        def snpeff_opts = record(db: snpeff_db, cache: snpeff_cache)

        snpeff = SNPEFF_SNPEFF(
            ch_vep_output.map { r -> r + args + snpeff_opts }
        )

        ch_snpeff_reports = snpeff.map { r ->
            record(id: r.id, report: r.report, summary_html: r.summary_html, genes_txt: r.genes_txt)
        }

        compressed = COMPRESS_VCF(
            snpeff.map { r ->
                r + record(
                    infile: r.vcf,
                    action: 'compress',
                    make_index: false,
                    out_ext: 'vcf',
                    htslib_bgziptabix_args: args.compress_vcf_args,
                    tabix_args: args.compress_tabix_args,
                )
            }
        )

        ch_snpeff_output = compressed.map { r -> record(id: r.id, vcf: r.output) }
    }
    else {
        ch_snpeff_output = ch_vep_output
        ch_snpeff_reports = channel.empty()
    }

    // Gather the files back together if they were scattered
    if (sites_per_chunk) {
        // Concatenate the VCFs back together with bcftools concat
        ch_scatter_counts = ch_scatter.map { r -> record(id: r.id, orig_id: r.orig_id, count: r.count) }
        ch_joined = ch_snpeff_output.join(ch_scatter_counts, by: 'id', remainder: true)

        ch_joined.subscribe { r ->
            if (r.vcf == null || r.orig_id == null) {
                error("ERROR: annotated VCF/scatter join has an unmatched element for id '${r.id}'.")
            }
        }

        ch_concat_input = ch_joined
            .map { r -> tuple(r.orig_id, r.count, record(vcf: r.vcf)) }
            .groupBy()
            .map { orig_id, items ->
                def sorted = items.toSorted { i -> i.vcf.name }
                record(id: orig_id, vcfs: sorted.collect { i -> i.vcf }.toList())
            }

        concatenated = BCFTOOLS_CONCAT(
            ch_concat_input.map { r -> r + args + record(tbi: [], output_prefix: "${r.id}_concat") }
        )

        // Sort the concatenate output (bcftools concat is unable to do this on its own)
        sorted = BCFTOOLS_SORT(
            concatenated.map { r -> r + args }
        )

        ch_ready_vcfs = sorted.map { r -> record(id: r.id, vcf: r.vcf) }
    }
    else {
        ch_ready_vcfs = ch_snpeff_output
    }

    // Index the resulting bgzipped VCFs

    // Split the bgzipped VCFs from the unzipped VCFs (only bgzipped VCFs should be indexed)
    indexed = INDEX_VCF(
        ch_ready_vcfs.filter { r -> r.vcf.extension == 'gz' }.map { r ->
            r + record(
                infile: r.vcf,
                action: 'compress',
                make_index: true,
                out_ext: 'vcf',
                htslib_bgziptabix_args: args.index_vcf_args,
                tabix_args: args.index_tabix_args,
            )
        }
    )

    ch_bgzip_tbi = ch_ready_vcfs
        .filter { r -> r.vcf.extension == 'gz' }
        .join(indexed.map { r -> record(id: r.id, tbi: r.index) }, by: 'id', remainder: true)

    ch_bgzip_tbi.subscribe { r ->
        if (r.vcf == null || r.tbi == null) {
            error("ERROR: bgzipped VCF/index join has an unmatched element for id '${r.id}'.")
        }
    }

    ch_vcf_tbi = ch_bgzip_tbi
        .mix(ch_ready_vcfs.filter { r -> r.vcf.extension != 'gz' }.map { r -> record(id: r.id, vcf: r.vcf, tbi: null) })

    emit:
    snpeff: Channel<SnpeffReports> = ch_snpeff_reports
    vcf_tbi: Channel<AnnotatedVcf> = ch_vcf_tbi
    vep_reports: Channel<VepReport> = ch_vep_reports
}

record VcfSample {
    id: String
    vcf: Path
    tbi: Path?
    custom_extra_files: List<Path>
}

record AnnotateArgs {
    bcftools_pluginscatter_args: String?
    ensemblvep_vep_args: String?
    vep_tabix_args: String?
    snpeff_snpeff_args: String?
    compress_vcf_args: String?
    compress_tabix_args: String?
    bcftools_concat_args: String?
    bcftools_sort_args: String?
    index_vcf_args: String?
    index_tabix_args: String?
}

record SnpeffReports {
    id: String
    report: Path
    summary_html: Path
    genes_txt: Path
}

record AnnotatedVcf {
    id: String
    vcf: Path
    tbi: Path?
}

record VepReport {
    id: String
    report: Path
}
