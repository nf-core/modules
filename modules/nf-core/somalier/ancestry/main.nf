// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SOMALIER_ANCESTRY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query_somalier_files: List<Path>,
        labels_tsv: Path,
        labelled_somalier_files: List<Path>,
        somalier_ancestry_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs query_somalier_files, 'query_files/*'
    stageAs labelled_somalier_files, 'labelled_files/*'

    output:
    record(
        id: id,
        tsv: file("*.somalier-ancestry.tsv"),
        html: file("*.somalier-ancestry.html"),
    )

    script:
    def args = somalier_ancestry_args ?: ''
    def prefix = output_prefix ?: id
    """
    somalier  \\
        ancestry  \\
        --labels ${labels_tsv} \$(find -L labelled_files -type f -name "*.somalier")  \\
        ++ ${query_somalier_files.join(' ')}  \\
        --output-prefix=${prefix}  \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.somalier-ancestry.tsv"
    touch "${prefix}.somalier-ancestry.html"
    """
}
