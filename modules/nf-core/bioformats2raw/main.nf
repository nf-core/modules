// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIOFORMATS2RAW {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        image: Path,
        bioformats2raw_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        omezarr: file("*ome.zarr"),
    )

    script:
    def args = bioformats2raw_args ?: ''
    def prefix = output_prefix ?: id

    """
    bioformats2raw \\
        ${image} \\
        ${prefix}.ome.zarr \\
        --max-workers ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    mkdir ${prefix}.ome.zarr
    """
}
