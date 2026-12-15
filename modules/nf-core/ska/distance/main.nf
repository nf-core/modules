// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SKA_DISTANCE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sketch_files: List<Path>,
        sketch_list: Path?,
        ska_distance_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        distances: file("*distances.tsv", optional: true),
        cluster_list: file("*clusters.tsv", optional: true),
        cluster_files: files("*cluster*.txt", optional: true),
        dot: file("*.dot", optional: true),
    )

    script:
    def args = ska_distance_args ?: ''
    def prefix = output_prefix ?: id
    def arg_list = sketch_list ? "-f ${sketch_list}" : ''
    """
    ska \\
        distance \\
        ${args} \\
        ${arg_list} \\
        -o ${prefix} \\
        ${sketch_files.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    def output_dist = ska_distance_args =~ "-d" ? "" : "touch ${prefix}.distances.tsv"
    def output_clust = ska_distance_args =~ "-c" ? "" : "touch ${prefix}.clusters.tsv"
    // this is not a complete criterion for this output but it is good enough
    def output_dot = ska_distance_args =~ "-S" || sketch_files.size() > 1 ? "touch ${prefix}.dot" : ""
    """
    ${output_dist}
    ${output_clust}
    # this is not how this works but it's the best we can do without knowing the input content
    for i in {1..${sketch_files.size()}}
    do
        touch ${prefix}.cluster\${i}.txt
    done
    ${output_dot}
    """
}
