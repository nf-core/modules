// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MEMOTE_RUN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        model: Path,
        memote_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json.gz"),
    )

    script:
    def args = memote_run_args ?: ''
    def prefix = output_prefix ?: id
    """
    export HOME=\${PWD}
    export COBRA_SOLVER=glpk_exact

    memote run \\
        --filename ${prefix}.json.gz \\
        --ignore-git \\
        ${args} \\
        ${model}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    export HOME=\${PWD}
    export COBRA_SOLVER=glpk_exact

    echo "" | gzip > ${prefix}.json.gz
    """
}
