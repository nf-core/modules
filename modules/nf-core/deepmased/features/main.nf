// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPMASED_FEATURES {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        deepmased_features_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        feature_table: file("*_feature_file_paths.tsv"),
        feature_files: file("*_feats.tsv{,.gz}"),
    )

    script:
    def args = deepmased_features_args ?: ''
    prefix = output_prefix ?: id
    if (prefix == "${id}_file_paths") {
        error("Input TSV filename matches output filename. Set output_prefix differently.")
    }
    """
    echo -e "bam\\tfasta" > ${prefix}_file_paths.tsv
    echo -e "${bam}\\t${fasta}" >> ${prefix}_file_paths.tsv

    DeepMAsED features \\
        ${prefix}_file_paths.tsv \\
        -p ${task.cpus} \\
        -o . \\
        -n ${prefix}_feature_file_paths.tsv \\
        ${args}

    """

    stub:
    prefix = output_prefix ?: id
    def args = deepmased_features_args ?: ''
    def suffix = args.contains('--gzip') ? '.gz' : ''
    """
    touch ${prefix}_feature_file_paths.tsv
    touch ${prefix}_feats.tsv${suffix}
    """
}
