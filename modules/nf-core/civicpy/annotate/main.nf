// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CIVICPY_ANNOTATE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        cache: Path?,
        annotation_genome_version: String,
        civicpy_annotate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
    )

    script:
    def args = civicpy_annotate_args ?: ''
    def prefix = output_prefix ?: id
    def cache_file = cache ? "\$PWD/${cache}" : "\$PWD/${prefix}.civicpy_cache.pkl"
    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    export CIVICPY_CACHE_FILE=${cache_file}

    civicpy annotate-vcf \\
        --input-vcf ${vcf} \\
        --output-vcf ${prefix}.vcf \\
        --reference ${annotation_genome_version} \\
        ${args}

    bgzip ${prefix}.vcf
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${vcf}" == "${prefix}.vcf.gz") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    echo "" | gzip > ${prefix}.vcf.gz
    """
}
