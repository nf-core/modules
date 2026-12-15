// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FUNGTION_FUNGTION {
    tag id
    label 'process_high'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        fasta: Path,
        pretrain: Path,
        fungtion_fungtion_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        predictions: file("${prefix}/${prefix}.csv"),
        analysis: file("${prefix}/${prefix}_analysis", type: 'dir', optional: true),
        html: file("${prefix}/${prefix}.html", optional: true),
        assets: file("${prefix}/${prefix}_assets", type: 'dir', optional: true),
        temp: file("${prefix}/${prefix}_temp_folder", type: 'dir', optional: true),
        log: file("${prefix}.log"),
    )

    script:
    def args = fungtion_fungtion_args ?: ''
    prefix = output_prefix ?: id
    def device = task.accelerator ? "cuda" : "cpu"
    """
    # Without this, the pipeline exit status can become tee's exit status,
    # which can mask a failing fungtion command.
    set -o pipefail

    fungtion \\
        ${args} \\
        --fasta ${fasta} \\
        --output-dir . \\
        --prefix ${prefix} \\
        --pretrain ${pretrain}/esm1b_t33_650M_UR50S.pt \\
        --device ${device} \\
        | tee ${prefix}.log
    """

    stub:
    def args = fungtion_fungtion_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "${args}"

    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.csv
    touch ${prefix}.log

    if [[ "${args}" != *"--skip-visualization"* ]]; then mkdir -p ${prefix}/${prefix}_analysis; fi
    if [[ "${args}" == *"--html-report"* ]]; then mkdir -p ${prefix}/${prefix}_assets && touch ${prefix}/${prefix}.html; fi
    if [[ "${args}" == *"--keep-temp"* ]]; then mkdir -p ${prefix}/${prefix}_temp_folder; fi
    """
}
