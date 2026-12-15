// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PCGR_GETREF {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bundleversion: String,
        genome: String
    )

    output:
    record(
        id: id,
        pcgrref: file(bundleversion, type: 'dir'),
    )

    script:
    // no args as this process is only for downloading and unpacking the reference data bundle, which doesn't require any additional arguments
    def bundle = "pcgr_ref_data.${bundleversion}.${genome}.tgz"
    """
    curl -O https://insilico.hpc.uio.no/pcgr/${bundle}
    gzip -dc ${bundle} | tar xvf -

    mkdir ${bundleversion}
    mv data/ ${bundleversion}
    """

    stub:
    """
    mkdir ${bundleversion}
    """
}
