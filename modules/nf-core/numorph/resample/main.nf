// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NUMORPH_RESAMPLE {
    tag id
    label 'process_low'

    container "quay.io/nf-core/numorph_analyze:1.0.0"

    input:
    record(
        id: String,
        stitch_directory: Path,
        parameter_file: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        resampled: file("results/resampled/", type: 'dir'),
    )

    script:

    """
    mkdir -p ./results/stitched

    ln -sr ${stitch_directory}/* results/stitched

    # resolve symlinks and paths
    stitch_directory=\$(readlink -f ./results/stitched)
    parameter_file=\$(readlink -f ${parameter_file})
    results_dir=\$(readlink -f ./results)

    numorph_analyze 'input_dir' \$stitch_directory \\
        'output_dir' \$results_dir \\
        'parameter_file' \$parameter_file \\
        'sample_name' ${id} \\
        'stage' 'resample' \\
        'NM_variables' '' \\
        'use_processed_images' 'stitched'
    """

    stub:
    def prefix = output_prefix ?: id

    """
    mkdir -p results/resampled

    touch results/resampled/${prefix}_resampled.tif
    """
}
