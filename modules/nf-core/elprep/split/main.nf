// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ELPREP_SPLIT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: List<Path>,
        elprep_split_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: files("output/**.{bam,sam}"),
    )

    script:
    def args = elprep_split_args ?: ''
    def prefix = output_prefix ?: id
    def single_end_flag = single_end ? " --single-end" : ""

    """
    # create directory and move all input so elprep can find and merge them before splitting
    mkdir input
    mv ${bam.join(' ')} input/

    mkdir ${prefix}
    mkdir logs

    elprep split \\
        input \\
        output/ \\
        ${args} \\
        ${single_end_flag} \\
        --nr-of-threads ${task.cpus} \\
        --log-path ./logs \\
        --output-prefix ${prefix}
    """

    stub:
    def args = elprep_split_args ?: ''
    def prefix = output_prefix ?: id
    def out_type = args.contains('--output-type bam') ? 'bam' : 'sam'

    """
    mkdir -p output

    touch output/${prefix}-group00001.${out_type}
    """
}
