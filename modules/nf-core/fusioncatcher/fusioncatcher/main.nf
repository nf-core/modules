// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FUSIONCATCHER_FUSIONCATCHER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastqs: List<Path>,
        reference: Path,
        fusioncatcher_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fusions: file("*.fusion-genes.txt", optional: true),
        summary: file("*.summary.txt", optional: true),
        log: file("*.log"),
    )

    script:
    def args = fusioncatcher_args ?: ''
    def prefix = output_prefix ?: id
    def input = fastqs.join(",")

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[FusionCatcher] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    fusioncatcher \\
        --input=${input} \\
        --output=. \\
        --data=${reference} \\
        --threads=${task.cpus} \\
        --Xmx=${avail_mem}M \\
        ${args}

    mv final-list_candidate-fusion-genes.txt ${prefix}.fusion-genes.txt
    mv summary_candidate_fusions.txt ${prefix}.summary.txt
    mv fusioncatcher.log ${prefix}.log
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fusion-genes.txt
    touch ${prefix}.summary.txt
    touch ${prefix}.log
    """
}
