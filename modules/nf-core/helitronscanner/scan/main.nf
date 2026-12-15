// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HELITRONSCANNER_SCAN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        command: String,
        lcv_filepath: Path?,
        buffer_size: Integer,
        helitronscanner_scan_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        scan: file("*.${command}")
    )

    script:
    if (command !in ['head', 'tail']) {
        error("[HELITRONSCANNER_SCAN] command argument should be 'head' or 'tail'")
    }
    if (!task.memory) {
        error('[HELITRONSCANNER_SCAN] Available memory not known. Specify process memory requirements to fix this.')
    }

    def args        = helitronscanner_scan_args ?: ''
    def prefix      = output_prefix ?: id

    def is_head     = command == 'head'
    def subcommand  = is_head           ? 'scanHead'    : 'scanTail'
    def lcvs_file   = is_head           ? 'head.lcvs'   : 'tail.lcvs'
    def lcv_arg     = lcv_filepath      ? "-lcv_filepath ${lcv_filepath}" : "-lcv_filepath \$HELITRONSCANNER_TRAININGSET_PATH/${lcvs_file}"
    def avail_mem   = (task.memory.toGiga() * 0.8).intValue()
    """
    # Nextflow changes the container --entrypoint to /bin/bash (container default entrypoint: /usr/local/env-execute)
    # Check for container variable initialisation script and source it.
    if [ -f "/usr/local/env-activate.sh" ]; then
        set +u  # Otherwise, errors out because of various unbound variables
        . "/usr/local/env-activate.sh"
        set -u
    fi

    HelitronScanner \\
        ${subcommand} \\
        -Xmx${avail_mem}g \\
        ${lcv_arg} \\
        -genome ${fasta} \\
        -buffer_size ${buffer_size} \\
        -threads_LCV ${task.cpus} \\
        ${args} \\
        -output ${prefix}.${command}
    """

    stub:
    if (command !in ['head', 'tail']) {
        error("[HELITRONSCANNER_SCAN] command argument should be 'head' or 'tail'")
    }
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.${command}
    """
}
