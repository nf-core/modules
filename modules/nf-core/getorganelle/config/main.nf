// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GETORGANELLE_CONFIG {
    tag organelle_type
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        organelle_type: String,
        getorganelle_config_args: String?
    )

    output:
    record(
        id: id,
        organelle_type: organelle_type,
        db: file("getorganelle", type: 'dir'),
    )

    script:
    def args = getorganelle_config_args ?: ''
    """
    get_organelle_config.py \\
        ${args} \\
        -a ${organelle_type} \\
        --config-dir getorganelle
    """

    stub:
    """
    mkdir -p getorganelle/{LabelDatabase,SeedDatabase}
    touch getorganelle/{LabelDatabase,SeedDatabase}/${organelle_type}.fasta
    """
}
