// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ELPREP_FILTER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        target_regions_bed: Path?,
        filter_regions_bed: Path?,
        intermediate_bqsr_tables: Set<Path>?,
        recall_file: Path?,
        reference_sequences: Path?,
        reference_elfasta: Path?,
        known_sites_elsites: Path?,
        run_haplotypecaller: Boolean,
        run_bqsr: Boolean,
        bqsr_tables_only: Boolean,
        get_activity_profile: Boolean,
        get_assembly_regions: Boolean,
        elprep_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.{bam,sam}"),
        logs: file("*.log"),
        metrics: file("*.metrics.txt", optional: true),
        recall: file("*.recall", optional: true),
        gvcf: file("*.vcf.gz", optional: true),
        table: file("*.table", optional: true),
        activity_profile: file("*.activity_profile.igv", optional: true),
        assembly_regions: file("*.assembly_regions.igv", optional: true)
    )

    script:
    def args = elprep_filter_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("--output-type sam") ? "sam" : "bam"

    // filter args
    def reference_sequences_cmd = reference_sequences ? "--replace-reference-sequences ${reference_sequences}" : ""
    def filter_regions_cmd      = filter_regions_bed  ? "--filter-non-overlapping-reads ${filter_regions_bed}" : ""

    // markdup args
    def markdup_cmd = args.contains("--mark-duplicates") ? "--mark-optical-duplicates ${prefix}.metrics.txt": ""

    // variant calling args
    def haplotyper_cmd = run_haplotypecaller ? "--haplotypecaller ${prefix}.g.vcf.gz": ""

    def fasta_cmd           = reference_elfasta   ? "--reference ${reference_elfasta}": ""
    def known_sites_cmd     = known_sites_elsites ? "--known-sites ${known_sites_elsites}": ""
    def target_regions_cmd  = target_regions_bed  ? "--target-regions ${target_regions_bed}": ""

    // bqsr args
    def bqsr_cmd = run_bqsr ? "--bqsr ${prefix}.recall": ""
    def bqsr_tables_only_cmd = bqsr_tables_only ? "--bqsr-tables-only ${prefix}.table": ""

    def intermediate_bqsr_cmd = intermediate_bqsr_tables ? "--bqsr-apply .": ""
    def input_recall_cmd = recall_file ? "--recal-file ${recall_file}" : ""
    // misc
    def activity_profile_cmd = get_activity_profile ? "--activity-profile ${prefix}.activity_profile.igv": ""
    def assembly_regions_cmd = get_assembly_regions ? "--assembly-regions ${prefix}.assembly_regions.igv": ""

    if ("${bam}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    elprep filter ${bam} ${prefix}.${suffix} \\
        ${reference_sequences_cmd} \\
        ${filter_regions_cmd} \\
        ${markdup_cmd} \\
        ${haplotyper_cmd} \\
        ${fasta_cmd} \\
        ${known_sites_cmd} \\
        ${target_regions_cmd} \\
        ${bqsr_cmd} \\
        ${bqsr_tables_only_cmd} \\
        ${intermediate_bqsr_cmd} \\
        ${input_recall_cmd} \\
        ${activity_profile_cmd} \\
        ${assembly_regions_cmd} \\
        --nr-of-threads ${task.cpus} \\
        --log-path ./ \\
        ${args}

    mv logs/elprep/*.log .
    """

    stub:
    def args = elprep_filter_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("--output-type sam") ? "sam" : "bam"
    def markdup_cmd = args.contains("--mark-duplicates") ? "touch ${prefix}.metrics.txt": ""
    def bqsr_cmd = run_bqsr ? "touch ${prefix}.recall": ""
    def haplotyper_cmd = run_haplotypecaller ? "echo | gzip > ${prefix}.g.vcf.gz": ""
    def bqsr_tables_only_cmd = bqsr_tables_only ? "echo | gzip > ${prefix}.table": ""
    def activity_profile_cmd = get_activity_profile ? "touch ${prefix}.activity_profile.igv": ""
    def assembly_regions_cmd = get_assembly_regions ? "touch ${prefix}.assembly_regions.igv": ""

    if ("${bam}" == "${prefix}.${suffix}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    touch ${prefix}.${suffix}
    touch elprep-\$(date +%Y-%m-%dT%H:%M:%S%z).log
    ${markdup_cmd}
    ${bqsr_cmd}
    ${haplotyper_cmd}
    ${bqsr_tables_only_cmd}
    ${activity_profile_cmd}
    ${assembly_regions_cmd}
    """
}
