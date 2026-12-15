// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CALDER2 {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cool: Path,
        resolution: String?,
        calder2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output_folder: file(prefix, type: 'dir'),
        intermediate_data_folder: file("${prefix}/intermediate_data", type: 'dir', optional: true),
    )

    script:
    def args = calder2_args ?: ''
    prefix = output_prefix ?: id
    def suffix = resolution ? "::/resolutions/${resolution}" : ""
    def cpus = task.cpus ?: 1
    """
    # getting binsize as mandatory input for calder
    binsize="\$(cooler info --field bin-size ${cool}${suffix})"

    calder --input ${cool}${suffix} \\
        --outpath ${prefix} \\
        --nproc ${cpus} \\
        --type cool \\
        --bin_size "\${binsize}" \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/sub_compartments
    mkdir -p ${prefix}/sub_domains

    touch ${prefix}/sub_compartments/all_sub_compartments.bed
    touch ${prefix}/sub_compartments/all_sub_compartments.tsv
    touch ${prefix}/sub_compartments/cor_with_ref.ALL.txt
    touch ${prefix}/sub_compartments/cor_with_ref.pdf
    touch ${prefix}/sub_compartments/cor_with_ref.txt

    touch ${prefix}/sub_domains/all_nested_boundaries.bed
    """
}
