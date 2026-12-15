// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTVEP_ANNOTATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        custom_extra_files: Path?,
        gff3: Path,
        fasta: Path?,
        fai: Path?,
        sa_files: Set<Path>?,
        cache_dir: Path?,
        output_format: String,
        fastvep_annotate_args: String?,
        bgzip_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs sa_files, 'fastvep_sa/*'

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz", optional: true),
        tab: file("${prefix}.tab.gz", optional: true),
        json: file("${prefix}.json.gz", optional: true),
        transcript_cache: file("${gff3.name}.fastvep.cache", optional: true),
    )

    script:
    def args = fastvep_annotate_args ?: ''
    def args2 = bgzip_args ?: ''
    prefix = output_prefix ?: "${id}_annotated"
    if (!(output_format in ['vcf', 'tab', 'json'])) {
        error("FASTVEP_ANNOTATE: invalid output_format '${output_format}'. Must be one of: vcf, tab, json.")
    }
    def fasta_arg = fasta ? "--fasta \"${fasta}\"" : ''
    def sa_arg = sa_files ? "--sa-dir fastvep_sa" : ''
    def cache_dir_arg = cache_dir ? "--cache-dir \"${cache_dir}\"" : ''
    """
    fastvep \\
        annotate \\
        --input "${vcf}" \\
        --output "${prefix}.${output_format}" \\
        --output-format ${output_format} \\
        --gff3 "${gff3}" \\
        ${fasta_arg} \\
        ${sa_arg} \\
        ${cache_dir_arg} \\
        --no-progress \\
        ${args}

    bgzip \\
        --threads ${task.cpus} \\
        ${args2} \\
        "${prefix}.${output_format}"
    """

    stub:
    prefix = output_prefix ?: "${id}_annotated"
    if (!(output_format in ['vcf', 'tab', 'json'])) {
        error("FASTVEP_ANNOTATE: invalid output_format '${output_format}'. Must be one of: vcf, tab, json.")
    }
    """
    echo "" | bgzip > "${prefix}.${output_format}.gz"
    touch "${gff3}.fastvep.cache"
    """
}
