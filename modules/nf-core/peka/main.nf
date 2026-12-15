// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PEKA {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        peaks: Path,
        crosslinks: Path,
        fasta: Path,
        fai: Path,
        gtf: Path,
        peka_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cluster: files("*mer_cluster_distribution*", optional: true),
        distribution: files("*mer_distribution*", optional: true),
        rtxn: files("*rtxn*", optional: true),
        pdf: files("*.pdf", optional: true),
        tsites: files("*thresholded_sites*.bed.gz", optional: true),
        oxn: files("*oxn*.bed.gz", optional: true),
        clust: files("*_clusters.csv", optional: true),
    )

    script:
    def args = peka_args ?: ''
    """
    # If the modification date and time of the fai is before the fasta then
    # there will be an error. Touching the file first avoids that.
    touch ${fai}
    mkdir tmp
    TMPDIR=\$(pwd)/tmp peka \\
        -i ${peaks} \\
        -x ${crosslinks} \\
        -g ${fasta} \\
        -gi ${fai} \\
        -r ${gtf} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_4mer_cluster_distribution_genome.tsv
    touch ${prefix}_4mer_distribution_genome.tsv
    touch ${prefix}_4mer_genome.pdf
    """
}
