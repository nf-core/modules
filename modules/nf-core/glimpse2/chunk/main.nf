// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GLIMPSE2_CHUNK {
    tag id
    label 'process_single'

    beforeScript """
        if cat /proc/cpuinfo | grep avx2 -q
        then
            echo "Feature AVX2 present on host"
        else
            echo "Feature AVX2 not present on host"
            exit 1
        fi
    """
    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        map: Path?,
        region: String,
        model: String,
        glimpse2_chunk_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        chunk_chr: file("*.txt"),
    )

    script:
    def prefix = output_prefix ?: id
    def args = glimpse2_chunk_args ?: ""
    def map_cmd = map ? "--map ${map}" : ""

    """
    GLIMPSE2_chunk \\
        ${args} \\
        ${map_cmd} \\
        --${model} \\
        --input ${input} \\
        --region ${region} \\
        --threads ${task.cpus} \\
        --output ${prefix}.txt
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "${id}\t${region}\t0\t0\t0\t0\t0\t0" > ${prefix}.txt
    """
}
