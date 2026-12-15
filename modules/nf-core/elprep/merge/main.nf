// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ELPREP_MERGE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: List<Path>,
        elprep_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("output/**.{bam,sam}"),
    )

    script:
    def args = elprep_merge_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("--output-type sam") ? "sam" : "bam"
    def single_end_flag = single_end ? " --single-end" : ""

    """
    # create directory and move all input so elprep can find and merge them before splitting
    mkdir input
    mv ${bam.join(' ')} input/

    elprep merge \\
        input/ \\
        output/${prefix}.${suffix} \\
        ${args} \\
        ${single_end_flag} \\
        --log-path . \\
        --nr-of-threads ${task.cpus}
    """

    stub:
    def args = elprep_merge_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = args.contains("--output-type sam") ? "sam" : "bam"
    """
    mkdir -p output
    touch output/${prefix}.${suffix}
    """
}
