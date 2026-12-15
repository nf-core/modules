// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRYCYCLER_CLUSTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        contigs: List<Path>,
        reads: Path,
        trycycler_cluster_args: String?,
        gzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cluster_dir: file("*", type: 'dir'),
    )

    script:
    def args = trycycler_cluster_args ?: ''
    def args2 = gzip_args ?: ''
    def prefix = output_prefix ?: id

    """
    trycycler \\
        cluster \\
        ${args} \\
        --assemblies ${contigs.join(' ')} \\
        --reads ${reads} \\
        --threads ${task.cpus} \\
        --out_dir ${prefix}

    gzip ${args2} ${prefix}/cluster_*/*/*.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/cluster_001/1_contigs
    echo "" | gzip > ${prefix}/cluster_001/1_contigs/A_contig_2a.fasta.gz
    touch ${prefix}/contigs.newick
    touch ${prefix}/contigs.phylip
    """
}
