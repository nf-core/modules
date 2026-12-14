// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process SCIMAP_MCMICRO {
    tag "$meta.id"
    label 'process_single'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4e/4e378b3a269664958fa7a36eba031e3466580861c28db8abf69366696bad2230/data'
        : 'community.wave.seqera.io/library/pip_scimap:f0caa606091373b3'}"

    input:
    tuple val(meta), path(cellbyfeature)

    output:
    tuple val(meta), path("*.csv")      , emit: csv     , optional:true
    tuple val(meta), path("*.h5ad")     , emit: h5ad    , optional:true
    tuple val("${task.process}"), val('scimap'), val('2.1.3'), topic: versions, emit: versions_scimap
    // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.

    when:
    task.ext.when == null || task.ext.when

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "Scimap module does not support Conda. Please use Docker / Singularity / Podman instead."
    }
    """
    mkdir numba_cache_dir
    export NUMBA_CACHE_DIR='./numba_cache_dir'

    scimap-mcmicro $cellbyfeature -o .
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "Scimap module does not support Conda. Please use Docker / Singularity / Podman instead."
    }
    """
    touch ${cellbyfeature.baseName}.h5ad.csv
    touch ${cellbyfeature.baseName}.h5ad
    """

}
