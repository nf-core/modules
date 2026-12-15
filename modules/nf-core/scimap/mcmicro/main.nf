// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SCIMAP_MCMICRO {
    tag id
    label 'process_single'

    container "docker.io/labsyspharm/scimap:2.1.3"

    input:
    record(
        id: String,
        cellbyfeature: Path
    )

    output:
    record(
        id: id,
        csv: file("*.csv", optional: true),
        h5ad: file("*.h5ad", optional: true),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("Scimap module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    """
    mkdir numba_cache_dir
    export NUMBA_CACHE_DIR='./numba_cache_dir'

    scimap-mcmicro ${cellbyfeature} -o .
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("Scimap module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    """
    touch ${cellbyfeature.baseName}.h5ad.csv
    touch ${cellbyfeature.baseName}.h5ad
    """
}
