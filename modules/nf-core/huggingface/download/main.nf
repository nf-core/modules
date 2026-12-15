// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.


nextflow.enable.types = true

process HUGGINGFACE_DOWNLOAD {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hf_repo: String,
        hf_file: String?,
        huggingface_download_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file(output_path),
    )

    script:
    def args = huggingface_download_args ?: ''
    def prefix = output_prefix ?: id
    def file_arg = hf_file ? "\"${hf_file}\"" : ''
    def local_dir = hf_file ? '.' : prefix
    output_path = hf_file ?: prefix
    """
    export HF_HOME="\$PWD/.hf_home"
    # Xet needs an explicit CA bundle in containers without a system trust store.
    export SSL_CERT_FILE="\${SSL_CERT_FILE:-\$(python -m certifi)}"

    hf download \\
        "${hf_repo}" \\
        ${file_arg} \\
        --local-dir "${local_dir}" \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    output_path = hf_file ?: prefix
    def create_output = hf_file ? "touch \"${output_path}\"" : "mkdir -p \"${output_path}\""
    """
    mkdir -p "\$(dirname "${output_path}")"
    ${create_output}
    """
}
