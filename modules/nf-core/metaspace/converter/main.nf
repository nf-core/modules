// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METASPACE_CONVERTER {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        ds_id: String,
        database_name_: String?,
        database_version_: String?,
        fdr_: String?,
        use_tic_: String?,
        metadata_as_obs_: String?
    )

    stage:
    stageAs file("${moduleDir}/scripts/run_metaspace_converter.py", checkIfExists: true), 'run_metaspace_converter.py'

    output:
    record(
        id: id,
        adata_object: file("AnnData_${ds_id}.h5ad"),
        sdata_object: file("SpatialData_${ds_id}.zarr"),
    )

    script:

    def database_name = database_name_ ?: 'HMDB'
    def database_version = database_version_ ?: 'v4'
    def fdr = fdr_ ?: '0.1'
    def use_tic = use_tic_ ?: 'true'
    def metadata_as_obs = metadata_as_obs_ ?: 'false'

    """
    ./run_metaspace_converter.py '${ds_id}' '${database_name}' '${database_version}' '${fdr}' '${use_tic}' '${metadata_as_obs}'
    """

    stub:
    """
    touch  AnnData_${ds_id}.h5ad
    touch  SpatialData_${ds_id}.zarr
    """
}
