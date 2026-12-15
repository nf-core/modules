// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CUSTOM_MULTIQCCUSTOMBIOTYPE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        count: Path,
        header: Path,
        custom_multiqccustombiotype_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/mqc_features_stat.py", checkIfExists: true), 'mqc_features_stat.py'

    output:
    record(
        id: id,
        tsv: file("*biotype_counts_mqc.tsv"),
        rrna: file("*biotype_counts_rrna_mqc.tsv"),
    )

    script:
    def args = custom_multiqccustombiotype_args ?: ''
    def prefix = output_prefix ?: id
    """
    ./mqc_features_stat.py '${count.name}' '${header.name}' '${prefix}' '${id}' '${args}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.biotype_counts_mqc.tsv
    touch ${prefix}.biotype_counts_rrna_mqc.tsv
    """
}
