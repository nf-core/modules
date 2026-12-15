// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METASPACE_DOWNLOAD {
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        dataset_id: String?,
        database: String?,
        version: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/metaspace_download.py", checkIfExists: true), 'metaspace_download.py'

    output:
    record(
        id: id,
        results: file("${dataset_id}_*.csv", optional: true),
        log: stdout(),
    )

    script:
    """
    ./metaspace_download.py '${dataset_id}' '${database}' '${version}'
    """

    stub:
    """
    if [[ "${database}" != "null" && "${version}" != "null" ]]; then
        touch ${dataset_id}_${database}_${version}.csv
    elif [[ "${database}" != "null" ]]; then
        touch ${dataset_id}_${database}_all_versions.csv
    else
        touch ${dataset_id}_all_databases.csv
    fi

    echo "Stub: Processing dataset_id: ${dataset_id}, database: ${database}, version: ${version}" > ${dataset_id}.log
    """
}
