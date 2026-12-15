// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMEM2_INDEX {
    tag "${fasta}"
    // NOTE Requires 28N GB memory where N is the size of the reference sequence, floor of 280M
    // source: https://github.com/bwa-mem2/bwa-mem2/issues/9
    // For bgzipped inputs this is scaled by a factor of 4.
    memory 280.MB * Math.ceil(fasta.size() / 10000000) * task.attempt * (fasta.name.endsWith("gz") ? 4 : 1)

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        index_dir_name: String?,
        bwamem2_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file(outdir, type: 'dir'),
    )

    script:
    outdir = index_dir_name ?: 'bwamem2'
    def prefix = output_prefix ?: "${fasta}"
    def args = bwamem2_index_args ?: ''
    """
    mkdir ${outdir}
    bwa-mem2 \\
        index \\
        ${args} \\
        -p ${outdir}/${prefix} \\
        ${fasta}
    """

    stub:
    outdir = index_dir_name ?: 'bwamem2'
    def prefix = output_prefix ?: "${fasta}"

    """
    mkdir ${outdir}
    touch ${outdir}/${prefix}.0123
    touch ${outdir}/${prefix}.ann
    touch ${outdir}/${prefix}.pac
    touch ${outdir}/${prefix}.amb
    touch ${outdir}/${prefix}.bwt.2bit.64
    """
}
