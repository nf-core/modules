// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHINYNGS_VALIDATEFOMCOMPONENTS {
    tag "${sample}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sample: Path,
        assay_files: List<Path>,
        feature_meta: Path?,
        contrasts: Path,
        shinyngs_validatefomcomponents_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        sample_meta: file("*/*.sample_metadata.tsv"),
        feature_meta: file("*/*.feature_metadata.tsv", optional: true),
        assays: files("*/*.assay.tsv"),
        contrasts: file("*/*.contrasts_file.tsv"),
    )

    script:
    // For full list of available args see
    // https://github.com/pinin4fjords/shinyngs/blob/develop/exec/validate_fom_components.R
    def args = shinyngs_validatefomcomponents_args ?: ''
    def prefix = output_prefix ?: id
    def feature = feature_meta ? "--feature_metadata '${feature_meta}'" : ''

    """
    validate_fom_components.R \\
        --sample_metadata "${sample}" \\
        ${feature} \\
        --assay_files "${assay_files.join(',')}" \\
        --contrasts_file "${contrasts}" \\
        --output_directory "${prefix}" \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}

    printf 'sample\\tcondition\\nsample1\\tcondition1\\nsample2\\tcondition2\\n' \\
        > ${prefix}/${prefix}.sample_metadata.tsv

    printf 'gene_id\\tgene_name\\ngene1\\tname1\\n' \\
        > ${prefix}/${prefix}.feature_metadata.tsv

    printf 'gene_id\\tsample1\\tsample2\\ngene1\\t1\\t2\\n' \\
        > ${prefix}/${prefix}.assay.tsv

    printf 'id\\tvariable\\treference\\ttarget\\tblocking\\tformula\\tmake_contrasts_str\\ncontrast1\\tcondition\\tcondition1\\tcondition2\\t\\t\\t\\n' \\
        > ${prefix}/${prefix}.contrasts_file.tsv
    """
}
