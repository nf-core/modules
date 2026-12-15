// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AUTOCYCLER_CLUSTER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gfa: Path,
        autocycler_cluster_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        clusters: files("clustering/${prefix}/qc_pass/*/*.gfa"),
        clusterstats: files("clustering/${prefix}/qc_pass/*/*.yaml"),
        newick: file("clustering/${prefix}/*.newick"),
        tsv: file("clustering/${prefix}/*.tsv"),
        pairwisedistances: file("clustering/${prefix}/*.phylip"),
        stats: file("clustering/${prefix}/*.yaml"),
    )

    script:
    def args = autocycler_cluster_args ?: ''
    prefix = output_prefix ?: id
    """
    autocycler cluster \\
        ${args} \\
        -a .

    mkdir ${prefix}
    mv clustering/* ${prefix}
    mv ${prefix} clustering
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir clustering/${prefix}/qc_pass/cluster_000 -p
    touch clustering/${prefix}/clustering.{newick,yaml,tsv}
    touch clustering/${prefix}/pairwise_distances.phylip
    touch clustering/${prefix}/qc_pass/cluster_000/0_untrimmed.{gfa,yaml}
    """
}
