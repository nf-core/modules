// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BASICPY {
    tag id
    label 'process_single'

    container "docker.io/labsyspharm/basicpy-docker-mcmicro:1.2.0-patch5"

    input:
    record(
        id: String,
        image: Path,
        basicpy_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        profiles: tuple(file("*-dfp.ome.tif"), file("*-ffp.ome.tif")),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("Basicpy module does not support Conda. Please use Docker / Singularity instead.")
    }
    def args = basicpy_args ?: ''
    def prefix = output_prefix ?: id
    """
    /opt/main.py -i ${image} -o . --output-flatfield ${prefix} --output-darkfield ${prefix} ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').findAll { p -> p in ['conda', 'mamba'] }.size() >= 1) {
        error("Basicpy module does not support Conda. Please use Docker / Singularity instead.")
    }
    def prefix = output_prefix ?: id
    """
    touch ${prefix}-dfp.ome.tif
    touch ${prefix}-ffp.ome.tif
    """
}
