// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MCSTAGING_MACSIMA2MC {
    tag id
    label 'process_single'

    container "community.wave.seqera.io/library/python_macsima2mc:e3c1eb940a13b88b"

    input:
    record(
        id: String,
        input_dir: Path,
        output_dir: String,
        mcstaging_macsima2mc_args: String?
    )

    output:
    record(
        id: id,
        out_dir: files("${output_dir}/*"),
    )

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("macsima2mc module in conda does not exist. Please use Docker / Singularity / Podman instead.")
    }

    def args = mcstaging_macsima2mc_args ?: ''

    """
    macsima2mc \
        -i ${input_dir} \
        -o ${output_dir} \
        ${args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("macsima2mc module in conda does not exist. Please use Docker / Singularity / Podman instead.")
    }

    """
    mkdir ${output_dir}
    mkdir ${output_dir}/well-rack-roi-exp
    touch ${output_dir}/well-rack-roi-exp/markers.csv
    mkdir ${output_dir}/well-rack-roi-exp/raw
    touch ${output_dir}/well-rack-roi-exp/raw/well-rack-roi-exp.ome.tif
    """
}
