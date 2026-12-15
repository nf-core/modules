// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FREYJA_UPDATE {
    tag db_name
    label 'process_single'


    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        db_name: String,
        freyja_update_args: String?
    )

    output:
    record(
        id: id,
        barcodes: file("${db_name}/*barcodes.*"),
        lineages_topology: file("${db_name}/*lineages.yml"),
        config: file("${db_name}/*pathogen_config.yml"),
        lineages_meta: file("${db_name}/*curated_lineages.json", optional: true),
    )

    script:
    def args = freyja_update_args ?: ''
    """
    mkdir -p ${db_name}
    freyja \\
        update \\
        ${args} \\
        --outdir ${db_name}
    """

    stub:
    """
    mkdir ${db_name}

    touch "${db_name}/usher_barcodes.csv"
    touch "${db_name}/lineages.yml"
    touch "${db_name}/curated_lineages.json"
    touch "${db_name}/pathogen_config.yml"

    """
}
