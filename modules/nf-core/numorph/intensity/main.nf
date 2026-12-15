// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process NUMORPH_INTENSITY {
    tag id
    label 'process_low'

    container "quay.io/nf-core/numorph_preprocessing:1.0.0"

    input:
    record(
        id: String,
        img_directory: Path,
        parameter_file: Path,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        variables: file("results/variables/", type: 'dir'),
        samples: file("results/samples/", type: 'dir'),
        NM_variable: file("results/NM_variables.mat"),
    )

    script:
    prefix = output_prefix ?: id

    """
    mkdir -p ./results

    # resolve symlinks and paths
    img_dir=\$(readlink -f ${img_directory})
    parameter_file=\$(readlink -f ${parameter_file})
    results_dir=\$(readlink -f ./results)

    numorph_preprocessing 'input_dir' \$img_dir 'output_dir' \$results_dir 'parameter_file' \$parameter_file 'sample_name' ${id} 'stage' 'intensity'
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ./results/samples/intensity_adjustment
    mkdir -p ./results/variables

    touch ./results/variables/adj_params.mat
    touch ./results/variables/path_table.mat
    touch ./results/variables/thresholds.mat
    touch ./results/NM_variables.mat
    touch ./results/samples/intensity_adjustment/${id}.png
    """
}
