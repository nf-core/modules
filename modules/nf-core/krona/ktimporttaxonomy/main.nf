// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KRONA_KTIMPORTTAXONOMY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        report: Path,
        taxonomy: Path,
        krona_ktimporttaxonomy_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs taxonomy, 'taxonomy.tab'

    output:
    record(
        id: id,
        html: file('*.html'),
    )

    script:
    def args = krona_ktimporttaxonomy_args ?: ''
    def prefix = output_prefix ?: id
    """
    TAXONOMY=\$(find -L . -name '*.tab' -exec dirname {} \\;)
    echo \$TAXONOMY

    ktImportTaxonomy \\
        ${args} \\
        -o ${prefix}.html \\
        -tax \$TAXONOMY/ \\
        ${report}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.html
    """
}
