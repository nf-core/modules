// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VEPYR_ANNOTATE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path?,
        cache: Path,
        fasta: Path?,
        fai: Path?,
        gzi: Path?,
        cache_version: Integer?,
        plugin_cache: Path?,
        vepyr_annotate_args: String?,
        tabix_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        tbi: file("${prefix}.vcf.gz.tbi"),
    )

    script:
    def args = vepyr_annotate_args ?: ''
    def args2 = tabix_args ?: ''
    prefix = output_prefix ?: "${id}_vepyr"
    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    if (!fasta) {
        error("VEPYR_ANNOTATE requires a reference FASTA: vepyr always annotates with --everything, which needs it.")
    }
    def version_arg = cache_version ? "--cache_version ${cache_version}" : ''
    def plugin_arg = plugin_cache ? "--plugin_cache_root ${plugin_cache}" : ''
    // --fork above 1 needs a tabix/CSI index, so a plain .vcf runs one pipeline
    def fork = tbi || "${vcf}".endsWith('.gz') ? task.cpus : 1
    def index_command = !tbi && "${vcf}".endsWith('.gz') ? "tabix -p vcf ${vcf}" : ''
    """
    ${index_command}

    vepyr annotate \\
        -i ${vcf} \\
        -o ${prefix}.vcf.gz \\
        --dir_cache ${cache} \\
        --fasta ${fasta} \\
        ${version_arg} \\
        ${plugin_arg} \\
        ${args} \\
        --fork ${fork} \\
        --no_progress

    tabix ${args2} ${prefix}.vcf.gz
    """

    stub:
    prefix = output_prefix ?: "${id}_vepyr"
    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
