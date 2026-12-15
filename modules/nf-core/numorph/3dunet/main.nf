// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NUMORPH_3DUNET {
    tag id
    label 'process_gpu'

    container "quay.io/nf-core/numorph-3dunet:1.0.9"

    input:
    record(
        id: String,
        img_directory: Path,
        parameter_file: Path,
        model_file: Path,
        numorph_3dunet_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cellcounts: file("${prefix}/", type: 'dir'),
    )

    script:
    def args = numorph_3dunet_args ?: ''
    prefix = output_prefix ?: id

    """
    echo "Checking GPU access:"
    nvidia-smi
    mkdir -p ${prefix}
    img_dir=\$(readlink -f ${img_directory})



    numorph_3dunet \\
        -i \$img_dir \\
        -o ${prefix} \\
        --model_file ${model_file} \\
        --sample_id ${prefix} \\
        ${args}

    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.csv
    touch ${prefix}/${prefix}_counts.csv

    """
}
