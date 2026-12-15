// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IQTREE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: List<Path>?,
        tree: Path?,
        tree_te: Path?,
        lmclust: Path?,
        mdef: Path?,
        partitions_equal: Path?,
        partitions_proportional: Path?,
        partitions_unlinked: Path?,
        guide_tree: Path?,
        sitefreq_in: Path?,
        constraint_tree: Path?,
        trees_z: Path?,
        suptree: Path?,
        trees_rf: Path?,
        iqtree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        phylogeny: file("*.treefile", optional: true),
        report: file("*.iqtree", optional: true),
        mldist: file("*.mldist", optional: true),
        lmap_svg: file("*.lmap.svg", optional: true),
        lmap_eps: file("*.lmap.eps", optional: true),
        lmap_quartetlh: file("*.lmap.quartetlh", optional: true),
        sitefreq_out: file("*.sitefreq", optional: true),
        bootstrap: file("*.ufboot", optional: true),
        state: file("*.state", optional: true),
        contree: file("*.contree", optional: true),
        nex: files("*.nex", optional: true),
        best_scheme: file("*.best_scheme", optional: true),
        splits: file("*.splits", optional: true),
        suptree: file("*.suptree", optional: true),
        alninfo: file("*.alninfo", optional: true),
        partlh: file("*.partlh", optional: true),
        siteprob: file("*.siteprob", optional: true),
        sitelh: file("*.sitelh", optional: true),
        treels: file("*.treels", optional: true),
        rate: file("*.rate", optional: true),
        mlrate: file("*.mlrate", optional: true),
        exch_matrix: file("GTRPMIX.nex", optional: true),
        log: file("*.log"),
    )

    script:
    def args = iqtree_args ?: ''
    def alignment_arg = alignment ? "-s ${alignment.join(',')}" : ''
    def tree_arg = tree ? "-t ${tree}" : ''
    def tree_te_arg = tree_te ? "-te ${tree_te}" : ''
    def lmclust_arg = lmclust ? "-lmclust ${lmclust}" : ''
    def mdef_arg = mdef ? "-mdef ${mdef}" : ''
    def partitions_equal_arg = partitions_equal ? "-q ${partitions_equal}" : ''
    def partitions_proportional_arg = partitions_proportional ? "-spp ${partitions_proportional}" : ''
    def partitions_unlinked_arg = partitions_unlinked ? "-sp ${partitions_unlinked}" : ''
    def guide_tree_arg = guide_tree ? "-ft ${guide_tree}" : ''
    def sitefreq_in_arg = sitefreq_in ? "-fs ${sitefreq_in}" : ''
    def constraint_tree_arg = constraint_tree ? "-g ${constraint_tree}" : ''
    def trees_z_arg = trees_z ? "-z ${trees_z}" : ''
    def suptree_arg = suptree ? "-sup ${suptree}" : ''
    def trees_rf_arg = trees_rf ? "-rf ${trees_rf}" : ''
    def prefix = output_prefix ?: id
    def memory = "${task.memory}".replaceAll(' ', '')
    // IQ-TREE rejects -mem when a partition model is in use:
    // "-mem option does not work with partition models yet".
    def partitioned = partitions_equal || partitions_proportional || partitions_unlinked
    def memory_arg = partitioned ? '' : "-mem ${memory}"
    """
    iqtree \\
        ${args} \\
        ${alignment_arg} \\
        ${tree_arg} \\
        ${tree_te_arg} \\
        ${lmclust_arg} \\
        ${mdef_arg} \\
        ${partitions_equal_arg} \\
        ${partitions_proportional_arg} \\
        ${partitions_unlinked_arg} \\
        ${guide_tree_arg} \\
        ${sitefreq_in_arg} \\
        ${constraint_tree_arg} \\
        ${trees_z_arg} \\
        ${suptree_arg} \\
        ${trees_rf_arg}\\
        -pre ${prefix} \\
        -nt AUTO \\
        -ntmax ${task.cpus} \\
        ${memory_arg}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch "${prefix}.treefile"
    touch "${prefix}.iqtree"
    touch "${prefix}.mldist"
    touch "${prefix}.lmap.svg"
    touch "${prefix}.lmap.eps"
    touch "${prefix}.lmap.quartetlh"
    touch "${prefix}.sitefreq"
    touch "${prefix}.ufboot"
    touch "${prefix}.state"
    touch "${prefix}.contree"
    touch "${prefix}.nex"
    touch "${prefix}.best_scheme"
    touch "${prefix}.splits"
    touch "${prefix}.suptree"
    touch "${prefix}.alninfo"
    touch "${prefix}.partlh"
    touch "${prefix}.siteprob"
    touch "${prefix}.sitelh"
    touch "${prefix}.treels"
    touch "${prefix}.rate"
    touch "${prefix}.mlrate"
    touch "GTRPMIX.nex"
    touch "${prefix}.log"
    """
}
