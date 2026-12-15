// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPSEQ_FILL {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        draft: Path,
        medium: Path?,
        gapseq_fill_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        filled: file("*-filled.RDS"),
        xml: file("*-filled.xml"),
        log: file("*.log", optional: true),
    )

    script:
    def args = gapseq_fill_args ?: ''
    def prefix = output_prefix ?: id
    def medium_arg = medium ? "-n ${medium}" : "-n \$gapseq_root/dat/media/ALLmed.csv"
    """
    gapseq_bin=\$(readlink -f \$(which gapseq))
    gapseq_root=\$(dirname "\$gapseq_bin")

    draft_model=\$(ls *-draft.RDS)

    gapseq \\
        fill \\
        -m \$draft_model \\
        ${medium_arg} \\
        ${args}

    # Rename output files
    filled_model=\$(ls *.RDS | grep -Ev '(-draft)\\.RDS' | head -n1)
    mv "\$filled_model" ${prefix}-filled.RDS

    filled_xml=\$(ls *.xml | grep -Ev '(-draft)\\.xml' | head -n1)
    mv "\$filled_xml" ${prefix}-filled.xml
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}-filled.RDS
    touch ${prefix}-filled.xml
    """
}
