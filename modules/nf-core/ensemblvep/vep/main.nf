// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ENSEMBLVEP_VEP {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    // optional: mutually exclusive with cache
    record(
        id: String,
        vcf: Path,
        custom_extra_files: List<Path>,
        genome: String,
        species: String,
        cache_version: String,
        cache: Path?,
        fasta: Path?,
        extra_files: List<Path>,
        gtf: Path?,
        gtf_tbi: Path?,
        ensemblvep_vep_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz", optional: true),
        tbi: file("${prefix}.vcf.gz.tbi", optional: true),
        tab: file("${prefix}.tab.gz", optional: true),
        json: file("${prefix}.json.gz", optional: true),
        report: file("*.html", optional: true),
        report_txt: file("*_summary.txt", optional: true),
    )

    script:
    def args = ensemblvep_vep_args ?: ''
    def args2 = tabix_args ?: ''
    def file_extension = args.contains("--vcf") ? 'vcf' : args.contains("--json") ? 'json' : args.contains("--tab") ? 'tab' : 'vcf'
    def compress_cmd = args.contains("--compress_output") ? '' : '--compress_output bgzip'
    prefix = output_prefix ?: id
    def dir_cache = cache ? "\${PWD}/${cache}" : "/.vep"
    def reference = fasta ? "--fasta ${fasta}" : ""
    // gtf and cache are mutually exclusive annotation sources: use a GTF
    // (e.g. for a custom/non-standard reference with no Ensembl cache)
    // when supplied, otherwise fall back to the existing cache behaviour
    // unchanged.
    def annotation_source = gtf ? "--gtf ${gtf}" : "--cache --cache_version ${cache_version} --dir_cache ${dir_cache}"
    def create_index = file_extension == "vcf" ? "tabix ${args2} ${prefix}.${file_extension}.gz" : ""
    """
    vep \\
        -i ${vcf} \\
        -o ${prefix}.${file_extension}.gz \\
        ${args} \\
        ${compress_cmd} \\
        ${reference} \\
        --assembly ${genome} \\
        --species ${species} \\
        ${annotation_source} \\
        --fork ${task.cpus}

    ${create_index}
    """

    stub:
    def args = ensemblvep_vep_args ?: ''
    prefix = output_prefix ?: id
    def file_extension = args.contains("--vcf") ? 'vcf' : args.contains("--json") ? 'json' : args.contains("--tab") ? 'tab' : 'vcf'
    def create_index = file_extension == "vcf" ? "touch ${prefix}.${file_extension}.gz.tbi" : ""
    def create_html_stats = !args.contains("--no_stats") && (!args.contains("--stats_text") || args.contains("--stats_html")) ? "touch ${prefix}_summary.html" : ""
    def create_txt_stats = !args.contains("--no_stats") && args.contains("--stats_text") ? "touch ${prefix}_summary.txt" : ""
    """
    echo "" | gzip > ${prefix}.${file_extension}.gz
    ${create_index}
    ${create_html_stats}
    ${create_txt_stats}
    """
}
