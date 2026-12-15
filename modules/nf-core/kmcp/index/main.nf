// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KMCP_INDEX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        compute_dir: Path,
        taxdmp: Set<Path>?,
        seq2taxidmap: Path?,
        kmcp_index_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs taxdmp, 'taxdmp/*'
    stageAs seq2taxidmap, 'taxdmp/*'

    output:
    record(
        id: id,
        kmcp: file(prefix, type: 'dir'),
        log: file("*.log"),
    )

    script:
    def args = kmcp_index_args ?: ''
    prefix = output_prefix ?: id
    """
    kmcp \\
        index \\
        --in-dir ${compute_dir} \\
        ${args} \\
        --threads ${task.cpus} \\
        --log ${prefix}.log \\
        --out-dir ${prefix}

    ## Optionally copy over taxonomy files if provided for downstream module
    ${taxdmp || seq2taxidmap ? "cp -r taxdmp/ ${prefix}/" : ''}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}.log

    ## Optionally copy over taxonomy files if provided for downstream module
    ${taxdmp || seq2taxidmap ? "cp -r taxdmp/ ${prefix}/" : ''}
    """
}
