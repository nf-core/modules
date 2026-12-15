// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CAALM_CAALM {
    tag id
    label 'process_high'

    conda "${task.accelerator ? "${moduleDir}/environment.gpu.yml" : "${moduleDir}/environment.yml"}"

    input:
    record(
        id: String,
        fasta: Path,
        level0: Path,
        level1: Path,
        level2: Path,
        caalm_caalm_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        predictions: file("${prefix}_predictions.tsv"),
        probabilities: file("${prefix}_probabilities.jsonl"),
        statistics: file("${prefix}_statistics.tsv"),
        embeddings_level0: file("${prefix}_level0_embeddings.npy", optional: true),
        embeddings_level1: file("${prefix}_level1_embeddings.npy", optional: true),
        embeddings_level2: file("${prefix}_level2_embeddings.npy", optional: true),
        log: file("${prefix}.log"),
    )

    script:
    def args = caalm_caalm_args ?: ''
    prefix = output_prefix ?: id
    def device = task.accelerator ? "cuda" : "cpu"
    """
    caalm \\
        ${args} \\
        --num-workers ${task.cpus} \\
        --device ${device} \\
        --level0-model ${level0} \\
        --level1-model ${level1} \\
        --level2-model ${level2}/model.pt \\
        --level2-faiss-dir ${level2}/faiss \\
        --level2-label-tsv-dir ${level2}/refdb \\
        --output-name ${prefix} \\
        -o . \\
        ${fasta} \\
        > ${prefix}.log
    """

    stub:
    def args = caalm_caalm_args ?: ''
    prefix = output_prefix ?: id
    """
    echo "${args}"

    touch ${prefix}_predictions.tsv
    touch ${prefix}_probabilities.jsonl
    touch ${prefix}_statistics.tsv
    touch ${prefix}.log

    if [[ "${args}" == *"--save-level0-embeddings"* ]]; then touch ${prefix}_level0_embeddings.npy; fi
    if [[ "${args}" == *"--save-level1-embeddings"* ]]; then touch ${prefix}_level1_embeddings.npy; fi
    if [[ "${args}" == *"--save-level2-embeddings"* ]]; then touch ${prefix}_level2_embeddings.npy; fi
    """
}
