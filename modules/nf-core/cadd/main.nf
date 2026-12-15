// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CADD {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    containerOptions prescored_dir
        ? "-v ${annotation_dir}:/cadd-scripts/data/annotations -v ${prescored_dir}:/cadd-scripts/data/prescored"
        : "-v ${annotation_dir}:/cadd-scripts/data/annotations"

    input:
    record(
        id: String,
        vcf: Path,
        annotation_dir: String,
        prescored_dir: String?,
        cadd_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv.gz")
    )

    script:
    def args = cadd_args ?: ''
    prefix = output_prefix ?: id
    """
    export XDG_CACHE_HOME=\$PWD/snakemake_cache
    export MPLCONFIGDIR=.
    mkdir -p \$XDG_CACHE_HOME

    CADD.sh \\
        -m \\
        -o ${prefix}.tsv.gz \\
        ${args} \\
        ${vcf}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.tsv.gz
    """
}
