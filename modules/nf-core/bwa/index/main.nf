// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWA_INDEX {
    tag "${fasta}"
    // NOTE requires 5.37N memory where N is the size of the database
    // source: https://bio-bwa.sourceforge.net/bwa.shtml#8
    memory Math.max(7 * fasta.size(), 1.GB.toBytes()).B

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        index_dir_name: String?,
        bwa_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file(outdir, type: 'dir'),
    )

    script:
    outdir = index_dir_name ?: 'bwa'
    def prefix = output_prefix ?: fasta.baseName
    def args = bwa_index_args ?: ''
    """
    mkdir ${outdir}
    bwa \\
        index \\
        ${args} \\
        -p ${outdir}/${prefix} \\
        ${fasta}
    """

    stub:
    outdir = index_dir_name ?: 'bwa'
    def prefix = output_prefix ?: fasta.baseName
    """
    mkdir ${outdir}
    touch ${outdir}/${prefix}.amb
    touch ${outdir}/${prefix}.ann
    touch ${outdir}/${prefix}.bwt
    touch ${outdir}/${prefix}.pac
    touch ${outdir}/${prefix}.sa
    """
}
