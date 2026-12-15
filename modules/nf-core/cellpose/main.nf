// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CELLPOSE {
    tag id
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        image: Path,
        model: Path?,
        cellpose_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mask: files("${prefix}/*masks.tif"),
        flows: file("${prefix}/*flows.tif", optional: true),
        cells: file("${prefix}/*seg.npy", optional: true),
    )

    script:
    def args = cellpose_args ?: ''
    def model_command = model ? "--pretrained_model ${model}" : ""
    def gpu_flag = task.accelerator ? "--use_gpu" : ""
    prefix = output_prefix ?: id
    """
    export OMP_NUM_THREADS=${task.cpus}
    export MKL_NUM_THREADS=${task.cpus}
    # Container runs as root with HOME=/ which is not writable
    export HOME=\$PWD
    export MPLCONFIGDIR=\$PWD/.matplotlib
    export CELLPOSE_LOCAL_MODELS_PATH=\$PWD/.cellpose
    mkdir -p \$MPLCONFIGDIR \$CELLPOSE_LOCAL_MODELS_PATH

    cellpose \\
        --image_path ${image} \\
        --save_tif \\
        --verbose \\
        ${gpu_flag} \\
        ${model_command} \\
        ${args}

    mkdir -p ${prefix}
    mv *masks.tif ${prefix}/
    mv *flows.tif ${prefix}/ 2>/dev/null || true
    mv *seg.npy ${prefix}/ 2>/dev/null || true
    """

    stub:
    def name = image.name
    def base = name.replaceFirst(/\.[^.]*$/, '')
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch ${prefix}/${base}_cp_masks.tif
    """
}
