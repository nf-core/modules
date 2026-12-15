// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LSA_COSINE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        expression_matrix: Path,
        lsa_cosine_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/cosine.R", checkIfExists: true), 'cosine.R'

    output:
    record(
        id: id,
        matrix: file("*_matrix.csv"),
        heatmap: file("*_heatmap.png"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    ./cosine.R '${expression_matrix.name}' '${prefix}' '${lsa_cosine_args ?: ''}'
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "dummy matrix data" >  ${prefix}_matrix.csv
    echo "dummy matrix data" >  ${prefix}_heatmap.png
    """
}
