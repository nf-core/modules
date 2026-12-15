// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LLAMACPPPYTHON_RUN {
    tag id
    label 'process_medium'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        prompt_file: Path,
        gguf_model: Path,
        llamacpppython_run_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/llama-cpp-python.py", checkIfExists: true), 'llama-cpp-python.py'

    output:
    record(
        id: id,
        output: file("${prefix}.txt"),
    )

    script:
    def args = llamacpppython_run_args ?: ''
    prefix = output_prefix ?: id
    """
    ./llama-cpp-python.py '${gguf_model.name}' '${prompt_file.name}' '${prefix}' '${args}'
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
