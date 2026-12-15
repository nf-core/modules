// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE2_SPLITREFERENCE {
    tag id
    label 'process_low'

    beforeScript """
    if cat /proc/cpuinfo | grep avx2 -q
    then
        echo "Feature AVX2 present"
    else
        echo "Feature AVX2 not present on node"
        exit 1
    fi
    """

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reference: Path,
        reference_index: Path,
        map: Path?,
        input_region: String,
        output_region: String,
        glimpse2_splitreference_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bin_ref: file("*.bin"),
    )

    script:
    def args = glimpse2_splitreference_args ?: ''
    def prefix = output_prefix ?: "${id}_${output_region.replace(":", "_")}"
    def map_command = map ? "--map ${map}" : ""

    """
    GLIMPSE2_split_reference \\
        ${args} \\
        --reference ${reference} \\
        ${map_command} \\
        --input-region ${input_region} \\
        --output-region ${output_region} \\
        --thread ${task.cpus} \\
        --output ${prefix}
    """

    stub:
    def prefix = output_prefix ?: "${id}_${output_region.replace(":", "_")}"
    """
    touch ${prefix}.bin
    """
}
